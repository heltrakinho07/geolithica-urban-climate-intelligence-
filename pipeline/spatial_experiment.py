"""12D reproducible fitting and product generation. No operational model export."""
import argparse
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from pipeline.drivers_models import SEED
from pipeline.experiment import provenance, save_json
from pipeline.reference_validation import sha
from pipeline.spatial_features import prepare
from pipeline.spatial_regression import evaluate, MODELS, EXTENSIONS
from pipeline.study import MAPUTO_PROJECT, MAPUTO_DISTRICTS
from pipeline.validation_grid import validation_grid


def run(root,name="stage12d",fit_only=False):
    if not name.startswith("stage12d") or not name.isidentifier() or name=="stage12d_cache":
        raise ValueError(name)
    out = root/"results"/name
    if out.exists():
        raise FileExistsError(out)
    c = validation_grid(root)
    pop,study,normal,meta,inv = prepare(root,c)
    print(inv.round(3).to_string(index=False),flush=True)
    old = root/"results/stage12c/evaluated.csv.gz"
    prior = pd.read_csv(old,usecols=["sector","x","y","year","target","OLS_ndmi","fold","error"])
    prior.rename(columns={"target":"old_target"},inplace=True)
    with threadpool_limits(limits=1):
        d,ext,tables = evaluate(pop,study,c.vector(c.land),normal,prior)
    tables["environment"] = inv
    if not fit_only:
        from pipeline.spatial_diagnostics import process
        tables.update(process(pop,d,ext,tables["support"],prior))
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest=Path(tmp)/"run"
        dest.mkdir()
        for key,frame in tables.items():
            frame.to_csv(dest/(key+".csv"),index=False)
        for key,frame in (("estimates",d),("extension_estimates",ext)):
            frame.to_csv(dest/(key+".csv.gz"),index=False,compression={"method":"gzip","mtime":0})
        if not fit_only:
            from pipeline.spatial_maps import export
            export(dest,c,d)
        prov = provenance(root,{"project":MAPUTO_PROJECT,"aoi_asset":MAPUTO_DISTRICTS})
        for k in ("scipy","scikit-learn","rasterio","pyproj","threadpoolctl"):
            prov["versions"][k] = version(k)
        paths = ["docs/spatial-drivers-protocol.md","results/stage12c/manifest.json",
                 "results/stage12c/evaluated.csv.gz","results/stage12a/manifest.json",
                 "results/stage11b_design/design.json","results/stage12d_cache/inventory.json"]
        save_json(dest/"manifest.json",{**prov,"inputs":{k:sha(root/k) for k in paths},
            "sources":meta,"training":[2023,2025],"additional":2024,"stability":[2022,2026],
            "suhi":False,"operational":False,"models":MODELS,"extensions":EXTENSIONS,
            "seed":SEED,"primary":"SLX500","outputs":{k.name:sha(k) for k in dest.iterdir()}})
        dest.rename(out)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--folder",default="stage12d")
    run(Path.cwd(),parser.parse_args().folder)
