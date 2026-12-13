"""Stage 12C: freeze the training domains, evaluate relative temperature, export observed support."""
from pathlib import Path
from importlib.metadata import version
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin

from pipeline.drivers_data import annual, static
from pipeline.drivers_models import SEED, metrics
from pipeline.experiment import provenance, save_json
from pipeline.expanded_evidence import read_json
from pipeline.reference_validation import sha
from pipeline.study import MAPUTO_DISTRICTS, MAPUTO_PROJECT
from pipeline.transfer_models import MODELS, run_models
from pipeline.transfer_sources import reserved
from pipeline.transfer_spatial import holm, intervals, moran, rook, variogram
from pipeline.validation_grid import validation_grid

BANDS = {"observed": "Observed median LST (C)", "estimated": "RF reconstructed median LST (C)",
         "absolute_error_signed": "Estimated minus observed LST (C)", "target": "Observed relative (C)",
         "RF_full": "RF relative (C)", "error": "Estimated minus observed relative (C)",
         "days": "Distinct valid UTC dates"}


def export_map(path, g, data):
    row = ((g.north-data.y.values)//100).astype(int)
    col = ((data.x.values-g.west)//100).astype(int)
    if not (np.array_equal(g.north-100*row-50, data.y) and np.array_equal(g.west+100*col+50, data.x)):
        raise ValueError("Shifted raster")
    if (row.min()<0 or col.min()<0 or row.max()>=g.height or col.max()>=g.width or
            data.duplicated(["x","y"]).any()):
        raise ValueError("Invalid raster locations")
    with rasterio.open(path, "w", driver="GTiff", height=g.height, width=g.width, count=len(BANDS),
                       dtype="float32", crs=g.crs, transform=from_origin(g.west, g.north, 100, 100),
                       compress="deflate", nodata=-9999.) as ds:
        for i, (k, desc) in enumerate(BANDS.items(), 1):
            a = np.full((g.height, g.width), -9999., "float32")
            a[row, col] = data[k]
            ds.write(a, i)
            ds.set_band_description(i, desc)
    with rasterio.open(path) as ds:
        for i, k in enumerate(BANDS, 1):
            a = ds.read(i, masked=True)
            if a.count() != len(data):
                raise ValueError("Raster support changed")
            np.testing.assert_allclose(a[row, col], data[k], atol=1e-5)


def verify_previous(root, data):
    previous = pd.read_csv(root/"results/stage12b/scores.csv")
    ref = previous[(previous.buffer==2000) & (previous.features=="full")]
    internal = data[(data.sector=="SOUTH") & (data.year==2026)]
    for v in ref.itertuples():
        sel = internal if v.fold == -1 else internal[internal.fold==v.fold]
        if len(sel) != v.n:
            raise ValueError("12B support mismatch")
        for key, value in metrics(sel.target.to_numpy(), sel[v.model+"_full"].to_numpy()).items():
            np.testing.assert_allclose(value, getattr(v, key), atol=1e-6, rtol=0)


def summarize(data, population):
    scores, spatial, curves, uncertainty, strata, gates, calibration = [], [], [], [], [], [], []
    q05, q95 = np.quantile(data.query("year==2026 and sector=='SOUTH'").error, [.05,.95])
    for (year, sector), d in data.groupby(["year","sector"]):
        key = {"year":year, "sector":sector}
        base = population[population.sector==sector]
        xy, target = d[["x","y"]].to_numpy(), d.target.to_numpy()
        edges = rook(xy)
        for model in MODELS:
            pred = d[model].to_numpy()
            primary = model=="RF_full"
            result = metrics(target, pred)
            scores.append({**key, "model": model, "scale": "relative", **result})
            spatial.append({**key, "model": model, "edges_used":"all",
                            **moran(pred-target, edges, 999 if primary else 0)})
            if primary and sector=="SOUTH":
                spatial.append({**key, "model": model, "edges_used":"within_fold",
                                **moran(pred-target, rook(xy, d.fold.values), 0)})
            for width in (5000,10000):
                ci = intervals(xy, target, pred, width)
                uncertainty.append({**key, "model":model, **ci})
                if primary and width==5000:
                    ok = (len(d)*2 >= len(base) and len(d) >= 100 and ci["regions30"] >= 10 and
                          result["r2"] is not None and result["r2"]>0 and ci["gain_lo"]>0)
                    gates.append({**key, "land":len(base), "evaluated":len(d),
                                  "pct":100*len(d)/len(base), "regions30": ci["regions30"],
                                  "r2": result["r2"], "gain_lo": ci["gain_lo"], "screen":bool(ok)})
        scores.append({**key, "model":"RF_full", "scale":"absolute",
                       **metrics(d.observed.to_numpy(), d.estimated.to_numpy())})
        curves.extend({**key, **row} for row in variogram(xy, d.error.to_numpy()))
        calibration.append({**key, "calibration":sector=="SOUTH" and year==2026,
                            "error05":q05, "error95":q95, "width": q95-q05,
                            "coverage_pct":100*d.error.between(q05,q95).mean()})
        for label in ("district","coast","lcz","new_zone","region","fold"):
            pop = base.groupby(label).size() if label in base else None
            for value in (pop.index if pop is not None else d[label].unique()):
                part = d[d[label]==value]
                row = {"n":0} if part.empty else metrics(part.target.to_numpy(), part.RF_full.to_numpy())
                strata.append({**key,"group":label,"value":value,
                               "land":pop.loc[value] if pop is not None else None, **row})
    s = pd.DataFrame(spatial)
    k = s.permutations > 0
    if k.sum() != 4:
        raise ValueError("Expected four primary diagnostics")
    s.loc[k,"p_holm"] = holm(s.loc[k,"p_upper"])
    return {"scores": pd.DataFrame(scores), "moran":s, "variogram":pd.DataFrame(curves),
            "intervals":pd.DataFrame(uncertainty), "subgroups":pd.DataFrame(strata),
            "screen":pd.DataFrame(gates), "calibration":pd.DataFrame(calibration)}


def run(root, folder="stage12c"):
    if not folder.isidentifier() or not folder.startswith("stage12c") or folder=="stage12c_cache":
        raise ValueError("Use a new review folder")
    out = root/"results"/folder
    if out.exists():
        raise FileExistsError(out)
    c = validation_grid(root)
    population = static(root, c)
    prior = read_json(root/"results/stage12b/manifest.json")
    if sha(root/"results/stage12b/scores.csv") != prior["outputs"]["scores.csv"]:
        raise ValueError("Changed 12B metrics")
    study = {}
    for year in (2023,2025,2026):
        frame, p, info, _ = annual(root, c, population, year)
        if info != prior["archives"][str(year)]:
            raise ValueError("Changed 12B input")
        study[year] = frame, p
    frame, p, info = reserved(root, c, population)
    study[2022] = frame, p
    data, splits, refs = run_models(study, c.vector(c.land))
    verify_previous(root, data)
    data["region"] = data.x//5000*10000+data.y//5000
    tables = summarize(data, population)
    tables.update(partitions=splits, references=refs)
    cols = ["sector","year","fold","x","y","region","days","target",*MODELS,"reference",
            "observed","estimated","error","absolute_error_signed","new_zone"]
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp)/"analysis"
        dest.mkdir()
        for name, t in tables.items():
            t.to_csv(dest/(name+".csv"), index=False)
        data[cols].to_csv(dest/"evaluated.csv.gz", index=False, compression={"method":"gzip","mtime":0})
        for year, d in data.groupby("year"):
            export_map(dest/f"surface_{year}.tif",c.grid,d)
        meta = provenance(root, {"project":MAPUTO_PROJECT,"aoi_asset":MAPUTO_DISTRICTS})
        for k in ("scipy","scikit-learn","xgboost","rasterio"):
            meta["versions"][k] = version(k)
        files = ["docs/transfer-protocol.md","results/stage12b/manifest.json","results/stage12b/scores.csv",
                 "results/stage12c_cache/inventory.json"]
        save_json(dest/"manifest.json", {**meta, "suhi":False, "operational":False, "seed":SEED,
            "training":[2023,2025],"previous_test":2026,"retrospective_test":2022,
            "new_archive":info,"bands":BANDS,"models":MODELS,"primary":"RF_full",
            "inputs":{k:sha(root/k) for k in files},"outputs":{p.name:sha(p) for p in dest.iterdir()}})
        dest.rename(out)
    print(tables["screen"].to_string(index=False))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", default="stage12c")
    run(Path.cwd(), parser.parse_args().folder)
