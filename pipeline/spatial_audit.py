"""Post hoc support and influence checks. No retraining or model selection."""
from pathlib import Path
import argparse

import numpy as np
import pandas as pd

from pipeline.experiment import save_json
from pipeline.matching_domain import hydro
from pipeline.matching_sources import load_maps, grid_at
from pipeline.reference_validation import sha
from pipeline.transfer_spatial import moran, rook
from pipeline.validation_grid import validation_grid, _map_on_grid


def leave_one_out(xy, gain, size):
    keys, groups = np.unique(xy//size, axis=0, return_inverse=True)
    if len(keys)<2:
        raise ValueError("Need two or more regions")
    groups = groups.ravel()
    n = np.bincount(groups)
    scores = (gain.sum()-np.bincount(groups,weights=gain))/(len(gain)-n)
    return pd.DataFrame({"size":size, "west":keys[:,0]*size, "south":keys[:,1]*size,
                         "removed":n,"remaining":len(gain)-n,"gain":scores})


def audit(root, name):
    out = root/"results"/name
    if (out/"audit.json").exists():
        raise FileExistsError(out)
    c = validation_grid(root)
    fields, _ = load_maps(root)
    grid = grid_at(root)
    def local(field):
        return _map_on_grid(grid,c.grid,field)
    wc = local(fields["wc"])
    coast = local(hydro(fields["wc"],grid)["broad"])<1
    main = pd.read_csv(out/"estimates.csv.gz").query("width==5000")
    areas, influence, spatial = [], [], []
    for (sector, year), part in main.groupby(["sector","year"]):
        xy = part[["x","y"]].to_numpy()
        rows = (c.grid.north-xy[:,1])//100
        cols = (xy[:,0]-c.grid.west)//100
        land = c.sectors()[sector]
        if not land[rows,cols].all() or (wc[land]==80).any():
            raise ValueError("Unexpected water or sector")
        e = (part.OLS-part.target).to_numpy()
        f = (part.SLX500-part.target).to_numpy()
        gain = abs(e)-abs(f)
        for size in (5000,10000):
            influence.append(leave_one_out(xy,gain,size).assign(year=year,sector=sector))
        edges = rook(xy,part.fold.to_numpy())
        for model, z in (("OLS",e),("SLX500",f)):
            spatial.append({"year":year,"sector":sector,"model":model,**moran(z,edges,0)})
        for label, mask in (("coast",coast),("interior",~coast),("built",wc==50),
                            ("wet_or_mangrove",np.isin(wc,[90,95])),
                            ("other_land",~np.isin(wc,[90,95])), ("bare",wc==60)):
            sel = mask[rows,cols]
            possible = (land & mask).sum()
            areas.append({"year":year,"sector":sector,"subset":label,"possible":possible,
                          "n":sel.sum(),"pct":100*sel.sum()/possible if possible else None,
                          "mae_OLS":abs(e[sel]).mean() if sel.any() else None,
                          "mae_SLX500":abs(f[sel]).mean() if sel.any() else None,
                          "gain":gain[sel].mean() if sel.any() else None})
    for k, table in (("influence",pd.concat(influence)),("within_fold",pd.DataFrame(spatial)),
                     ("subsets",pd.DataFrame(areas))):
        table.to_csv(out/(k+".csv"),index=False)
    save_json(out/"audit.json",{k:sha(out/k) for k in ("influence.csv","within_fold.csv","subsets.csv",
                                                        "supplement.json")}|{"pipeline/spatial_audit.py":sha(Path(__file__))})


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", default="stage12d")
    audit(Path.cwd(),parser.parse_args().folder)
