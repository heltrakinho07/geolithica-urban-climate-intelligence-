"""12D: neighbourhood covariates are computed without any temperature values."""
import warnings
import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree

from pipeline.drivers_data import static, annual
from pipeline.expanded_evidence import read_json
from pipeline.matching_domain import hydro
from pipeline.matching_sources import load_maps, grid_at
from pipeline.reference_validation import sha
from pipeline.spatial_environment import read, YEARS
from pipeline.spatial_year import load_year, workspace
from pipeline.transfer_sources import reserved
from pipeline.validation_grid import _map_on_grid


def coast_normal(root, context):
    grid = grid_at(root)
    maps, _ = load_maps(root)
    water = hydro(maps["wc"], grid)["broad"] == 0
    d, ij = distance_transform_edt(~water, return_indices=True)
    rows, cols = np.ogrid[:water.shape[0],:water.shape[1]]
    def component(v):
        normal = np.divide(v, d, out=np.full_like(d,np.nan), where=d>0)
        return _map_on_grid(grid,context.grid,normal)[context.land]
    return component(cols-ij[1]),component(ij[0]-rows)


def matrix(xy, radius):
    """One unit-weight edge per distinct pair of nearby land cells in this sector."""
    ij = cKDTree(xy).query_pairs(radius,output_type="ndarray")
    a = csr_matrix((np.ones(len(ij),np.float32),(ij[:,0],ij[:,1])),shape=(len(xy),)*2)
    return a+a.T


def neighbours(W, features):
    x = np.asarray(features, float)
    good = np.isfinite(x).all(axis=1)
    possible = np.asarray(W.sum(axis=1)).ravel()
    count = W @ good.astype(float)
    totals = W @ np.where(good[:,None], x, 0.)
    ok = (count >= 5) & (count*5 >= possible*4)
    out = np.full((len(x),x.shape[1]+1),np.nan)
    out[ok,:-1] = totals[ok]/count[ok,None]
    square = W @ np.where(good,x[:,-1]**2,0.)
    out[ok,-1] = np.sqrt(np.maximum(0,square[ok]/count[ok]-out[ok,-2]**2))
    return out


def spatial_lags(pop, study):
    for radius in (500,1000):
        names = [k+str(radius) for k in ("W_ndmi","W_fraction","W_density","W_height","SD_height")]
        for frame, _, _ in study.values():
            frame[names] = np.nan
        for sector in ("NORTH","SOUTH"):
            sel = pop.sector==sector
            W = matrix(pop.loc[sel,["x","y"]].to_numpy(),radius)
            for frame, _, _ in study.values():
                values = frame.loc[sel,["ndmi","fraction","n75","building_h"]]
                frame.loc[sel,names] = neighbours(W, values)
            del W


def weather(dates, admitted, valid, meteo, meta, normal):
    """Aggregate over distinct thermally supported days. Do not use temperature magnitude."""
    selected = sorted(set(np.asarray(dates)[admitted]))
    out = {}
    east, north = normal
    if not selected:
        return {k:np.full(len(east),np.nan) for k in ("soil","onshore","change")}
    idx = [meta["dates"].index(day) for day in selected]
    ok = np.stack([valid[(np.asarray(dates)==day)&admitted].any(0) for day in selected])
    src = meteo["native"][idx]
    def field(k):
        return src[:,k,:][:,meteo["era_id"]]
    morning = field(1)*east+field(2)*north
    night = field(3)*east+field(4)*north
    for name, x in (("soil",field(0)),("onshore",morning),("change",morning-night)):
        keep = ok & np.isfinite(x)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore",message="All-NaN slice encountered")
            out[name] = np.where(keep.sum(axis=0)>=3,np.nanmedian(np.where(keep,x,np.nan),axis=0),np.nan)
    return out


def prepare(root,c):
    pop = static(root,c)
    normal = coast_normal(root,c)
    prev = read_json(root/"results/stage12b/manifest.json")
    old = read_json(root/"results/stage12c/manifest.json")
    for k in ("scores.csv","evaluated.csv.gz"):
        if sha(root/"results/stage12c"/k) != old["outputs"][k]:
            raise ValueError("Changed 12C data")
    height, hinfo = read(root,c,2018,"height")
    pop["building_h"] = height["building_h"].astype(float)
    pop["log_density"] = np.log1p(pop.n75.to_numpy(dtype=float))
    catalog, study, inventory = {"height":hinfo}, {}, []
    for year in YEARS:
        if year==2024:
            frame,p = load_year(root,c,pop)
            info = read_json(workspace(root)/"inventory.json")
        elif year==2022:
            frame,p,info = reserved(root,c,pop)
            if info!=old["new_archive"]:
                raise ValueError("Changed 2022 inputs")
        else:
            frame,p,info,_ = annual(root,c,pop,year)
            if info!=prev["archives"][str(year)]:
                raise ValueError("Changed 12B inputs")
        catalog[str(year)] = {"imagery":info}
        for k in ("albedo","et"):
            a,meta = read(root,c,year,k)
            catalog[str(year)][k] = meta
            for key,v in a.items():
                frame[key] = v
        era,meta = read(root,c,year,"era")
        if sorted(set(i["date"] for i in p.passes))!=meta["dates"]:
            raise ValueError("Weather dates changed")
        catalog[str(year)]["era"] = meta
        frame["era_id"] = era["era_id"]
        for sector, g in frame[frame.sector!="ISLAND"].groupby("sector"):
            row = {"year":year,"sector":sector,"land":len(g),"height_cells":g.building_h.count(),
                   "height_median":g.building_h.median(),"density_median":g.n75.median(),
                   "era_native":g.era_id.nunique()}
            for k in ("albedo","et"):
                row[k+"_land"] = g[k].count()
                row[k+"_native"] = g.loc[g[k].notna(), k+"_id"].nunique()
                row[k+"_median"] = g[k].median()
            inventory.append(row)
        study[year] = (frame,p,(era,meta))
    spatial_lags(pop,study)
    return pop,study,normal,catalog,pd.DataFrame(inventory)
