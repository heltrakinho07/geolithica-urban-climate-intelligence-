"""Article 06. Run offline after green_sources and green_boundaries."""
import argparse
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from pipeline.drivers_data import annual, static
from pipeline.experiment import provenance, save_json
from pipeline.expanded_evidence import read_json
from pipeline.green_boundaries import compare
from pipeline.green_pairs import matching, contrasts, assess, SPECS, SEED
from pipeline.green_parks import inventory
from pipeline.green_sources import load, workspace
from pipeline.matching_sources import grid_at, load_maps
from pipeline.reference_validation import sha
from pipeline.spatial_environment import read
from pipeline.spatial_year import load_year
from pipeline.study import MAPUTO_DISTRICTS, MAPUTO_PROJECT
from pipeline.thermal_passages import L2SP, EMISSIVITY, NATIVE, STRUCTURAL, CLEAR
from pipeline.transfer_sources import reserved
from pipeline.urban_contrasts import day_support
from pipeline.validation_grid import validation_grid, _map_on_grid

YEARS = (2025,2022,2023,2024,2026)


def contexts(root,c):
    data,meta,osm = load(root,c)
    asset = read_json(workspace(root)/"asset_aligned.json")
    if (asset["asset"]!=MAPUTO_DISTRICTS or asset["district_disagreements"] or asset["land_mask_changes"]
            or asset["legacy_hash"]!=sha(root/"results/qa_aligned_2025.npz")):
        raise ValueError("Earth Engine grid differs from 07")
    meta["asset_check"] = asset
    districts,flow = compare(c,data["district"],meta["districts"]["names"])
    pop = static(root,c)
    pop["geomoz"] = data["district"][c.land]
    pop["agreed"] = pop.geomoz==pop.district
    fields,_ = load_maps(root)
    pop["wc"] = _map_on_grid(grid_at(root),c.grid,fields["wc"])[c.land]
    pop["screen"] = pop.agreed & ~pop.wc.isin([0,80,90,95]) & pop.sector.ne("ISLAND")
    h,meta["height"] = read(root,c,2018,"height")
    pop["building_h"] = h["building_h"]
    return pop,data,meta,osm,{"districts":districts,"crosswalk":flow}


def acquire(root,c,pop,year,data):
    if year==2022:
        d,p,info = reserved(root,c,pop)
    elif year==2024:
        d,p = load_year(root,c,pop)
        info = read_json(root/"results/stage12d_cache/inventory.json")
    else:
        d,p,info,_ = annual(root,c,pop,year)
    if year==2025:
        for k in ("evi","tree","green"):
            mask = data["evi_support" if k=="evi" else "dw_support"]>=.9
            d[k] = np.where(mask,data[k],np.nan)
            if not d[k].dropna().between(-1 if k=="evi" else 0,1).all():
                raise ValueError(k)
        if (d.tree>d.green).any():
            raise ValueError("Tree support exceeds green support")
    d["eligible"] = d.screen & d.complete
    d["built_class"] = np.select([d.fraction<.1,d.fraction<.5],["sparse","mixed"],default="dense")
    if p.year!=year or p.season!="cool" or len({s["pass_id"] for s in p.passes})!=len(p.passes):
        raise ValueError("Unexpected thermal inventory")
    return d,p,info


def audit(d,year,p,land,dates):
    flags = p.flags[:,land]
    steps = {name:day_support((flags&bit)>0,dates) for name,bit in
             zip(("l2sp","emissivity","native","clear","structural"),(L2SP,EMISSIVITY,NATIVE,CLEAR))}
    valid = p.valid("PRIMARY")[:,land]
    steps["qa"] = day_support(valid,dates)
    rows = []
    for (sector,coast),q in d.groupby(["sector",d.broad<1]):
        ix = q.index
        rows.append(dict(year=year,sector=sector,coastal=coast,land=len(q),agreed=q.agreed.sum(),
                         screened=q.screen.sum(),optical=q.eligible.sum(),dates=len(set(dates)),
                         no_emissivity=(steps["emissivity"][ix]==0).sum(),
                         **{k:int((v[ix]>=3).sum()) for k,v in steps.items()},
                         joint=int(((steps["qa"][ix]>=3)&q.eligible).sum())))
    return rows,steps


def pairs_table(d,p,days,year,spec):
    out = p.drop(columns=["u","v"]).copy()
    out["year"],out["spec"] = year,spec
    for k,idx in (("low",p.u),("high",p.v)):
        for name in ("x","y","ndvi20","fraction","broad","height","slope","ndmi"):
            out[k+"_"+name] = d[name].to_numpy()[idx]
    out["days"] = days.count(axis=1)
    out["delta"] = days.median(axis=1).where(out.days>=3)
    return out


def field_review(d,steps,temps,valid,dates):
    """Screening for field verification, without a population or access score."""
    from warnings import catch_warnings,simplefilter
    zone = d.eligible & (d.fraction>=.10) & (steps["qa"]>=3)
    dates = np.asarray(dates)
    centred = np.full(temps.shape,np.nan)
    for sector in ("NORTH","SOUTH"):
        mask = (zone & (d.sector==sector)).to_numpy()
        for i,x in enumerate(temps):
            k = mask & valid[i]
            if k.sum()>=max(30,.30*mask.sum()):
                centred[i,k] = x[k]-np.median(x[k])
    with catch_warnings():
        simplefilter("ignore",RuntimeWarning)
        days = np.stack([np.nanmedian(centred[dates==dt],axis=0) for dt in np.unique(dates)])
        delta = np.nanmedian(days,axis=0)
    enough = np.isfinite(days).sum(axis=0)>=3
    delta[~enough] = np.nan
    priority = enough & (delta>=1) & (d.ndvi20<.30) & (d.green<.10)
    a = d[["sector","district","x","y","coast","agreed","screen","eligible"]].copy()
    a["qa_days"] = steps["qa"]
    a["emissivity_days"] = steps["emissivity"]
    a["reviewable"] = enough
    a["relative_c"] = delta
    a["visit"] = priority
    return a


def run(root,name="stage12e"):
    if not name.startswith("stage12e") or not name.isidentifier():
        raise ValueError(name)
    out = root/"results"/name
    if out.exists():
        raise FileExistsError(out)
    c = validation_grid(root)
    land = c.vector(c.land)
    pop,data,meta,osm,tables = contexts(root,c)
    former = read_json(root/"docs/resultados-2025/stage12d/manifest.json")["sources"]
    if former["height"]!=meta["height"]:
        raise ValueError("Changed height grid")
    support,results,balances,pairs,raw,annual_support = [],[],[],[],[],[]
    for year in YEARS:
        d,p,info = acquire(root,c,pop,year,data)
        if info!=former[str(year)]["imagery"]:
            raise ValueError("12D archive changed")
        meta[str(year)] = info
        dates = [s["date"] for s in p.passes]
        t = p.lst[:,land]
        valid = p.valid("PRIMARY")[:,land]
        rows,steps = audit(d,year,p,land,dates)
        support.extend(rows)
        annual_support.append(pd.DataFrame(dict(qa=steps["qa"]>=3,emis=steps["emissivity"]>0,
                                                 joint=(steps["qa"]>=3)&d.eligible)))
        if year==2025:
            tables.update(inventory(c,d,osm,t,valid,dates))
            sites = field_review(d,steps,t,valid,dates)
            tables["field"] = sites
            tables["district_support"] = sites.groupby("district")[
                ["agreed","screen","eligible","reviewable","visit"]].sum().reset_index()
            tables["vegetation"] = d[d.eligible].groupby(["geomoz","built_class"])[
                ["ndvi20","ndmi","evi","tree","green","fraction"]].median().reset_index()
        for spec in SPECS if year==2025 else ["primary"]:
            q = matching(d,spec)
            ok = p.valid(spec)[:,land] if spec in ("A","B") else valid
            days = contrasts(q,t,ok,dates)
            measures,checks = assess(d,year,spec,q,days)
            results.extend(measures)
            balances.extend(checks)
            part = pairs_table(d,q,days,year,spec)
            part["pair"] = part.index
            pairs.append(part)
            obs = days.rename_axis(index="pair",columns="date").stack().rename("difference").reset_index()
            raw.append(obs.assign(year=year,spec=spec))
            print(year,spec,len(part),part.delta.count(),flush=True)
    count = sum(x.astype(int) for x in annual_support)
    count["sector"] = pop.sector
    count["coastal"] = pop.broad<1
    tables.update(support=pd.DataFrame(support),contrasts=pd.DataFrame(results),
                  balance=pd.DataFrame(balances),pairs=pd.concat(pairs),observations=pd.concat(raw),
                  persistence=count.value_counts().rename("cells").reset_index())
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp)/"analysis"
        dest.mkdir()
        for k,v in tables.items():
            if k in ("field","pairs","observations"):
                v.to_csv(dest/(k+".csv.gz"),index=False,compression=dict(method="gzip",mtime=0))
            else:
                v.to_csv(dest/(k+".csv"),index=False)
        prov = provenance(root,dict(project=MAPUTO_PROJECT,aoi_asset=MAPUTO_DISTRICTS))
        for k in ("rasterio","pyproj","scipy","geomoz"):
            prov["versions"][k] = version(k)
        save_json(dest/"manifest.json",{**prov,"sources":meta,"years":YEARS,"seed":SEED,
            "protocol":sha(root/"docs/green-protocol.md"),"suhi":False,"operational":False,
            "outputs":{f.name:sha(f) for f in dest.iterdir()}})
        dest.rename(out)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder",default="stage12e")
    run(Path.cwd(),parser.parse_args().folder)
