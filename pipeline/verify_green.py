"""Recompute all released daily contrasts from local Landsat archives without the matching code."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from statistics import median

import numpy as np
import pandas as pd

from pipeline.expanded_evidence import read_json
from pipeline.reference_validation import sha
from pipeline.thermal_passages import _cache_path
from pipeline.validation_grid import validation_grid


def verify(root,out):
    c = validation_grid(root)
    rows,cols = np.where(c.active)
    cells = {(c.grid.west+100*j+50,c.grid.north-100*i-50):k for k,(i,j) in enumerate(zip(rows,cols))}
    manifest = read_json(out/"manifest.json")
    p = pd.read_csv(out/"pairs.csv.gz")
    obs = pd.read_csv(out/"observations.csv.gz")
    expected = {(v.year,v.spec,v.pair,v.date):v.difference for v in obs.itertuples()}
    if len(expected)!=len(obs):
        raise ValueError("Repeated daily contrast")
    deviations = []
    for year,q in p.groupby("year"):
        work = {2022:"stage12c_cache",2024:"stage12d_cache"}.get(year)
        location = root/"results"/work if work else root
        path = _cache_path(location,c,year,"cool")
        if sha(path)!=manifest["sources"][str(year)]["thermal"]["sha256"]:
            raise ValueError("Changed Landsat archive")
        with np.load(path,allow_pickle=False) as z:
            tier,t = z["tier"],z["lst"]
            _,passes = json.loads(z["inventory"].item())
        for v in q.itertuples():
            i = cells[v.low_x,v.low_y]
            j = cells[v.high_x,v.high_y]
            level = {"A":2,"B":1}.get(v.spec,3)
            daily = defaultdict(list)
            for k,scene in enumerate(passes):
                if tier[k,i]>=level and tier[k,j]>=level:
                    daily[scene["date"]].append(float(t[k,i])-float(t[k,j]))
            if len(daily)!=v.days:
                raise ValueError("Incorrect day count")
            for day,values in daily.items():
                deviations.append(abs(median(values)-expected.pop((year,v.spec,v.pair,day))))
    if expected or not np.isfinite(deviations).all() or max(deviations)>1e-9:
        raise ValueError("Unverified pairing or value")
    return {"pairs_including_sensitivities":len(p),"daily_contrasts":len(deviations),
            "max_abs_error":max(deviations),"manifest":sha(out/"manifest.json")}


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder",default="stage12e")
    print(json.dumps(verify(Path.cwd(),Path.cwd()/"results"/parser.parse_args().folder)))
