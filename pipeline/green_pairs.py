"""12E fixed optical matching and separate spatial and date resampling."""
import warnings
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

SEED = 12027
SPECS = ("primary","A","B","shift","no_crops","moisture","morphology","evi")
COVARS = ["ndvi20","ndmi","fraction","height","slope","broad","n75","building_h","tree","green","evi"]


def matching(d,spec):
    """No thermal information. u and v are positions in the fixed land vector."""
    if spec not in SPECS or not d.index.equals(pd.RangeIndex(len(d))):
        raise ValueError("Unknown design or unordered cells")
    eligible = d.eligible.to_numpy().copy()
    if spec=="no_crops":
        eligible &= d.wc.to_numpy()!=40
    shift = 1000 if spec=="shift" else 0
    block = (d.x-shift)//2000*10000+(d.y-shift)//2000
    score,low,high = (d.evi,.2,.35) if spec=="evi" else (d.ndvi20,.30,.50)
    a = np.flatnonzero(eligible & (score<low))
    b = np.flatnonzero(eligible & (score>=high))
    xy = d[["x","y"]].to_numpy()
    edges = cKDTree(xy[a]).sparse_distance_matrix(cKDTree(xy[b]),1000,output_type="ndarray")
    i,j,r = a[edges["i"]],b[edges["j"]],edges["v"]
    keep = r>=200
    for val in (block,d.district,d.coast,d.built_class):
        x = val.to_numpy()
        keep &= x[i]==x[j]
    cost = r/1000
    limits = dict(broad=.5,height=10,slope=3,fraction=.05)
    if spec=="moisture":
        limits["ndmi"] = .10
    if spec=="morphology":
        limits.update(n75=5,building_h=3)
    for name,lim in limits.items():
        x = d[name].to_numpy(float)
        delta = abs(x[i]-x[j])
        keep &= delta<=lim+1e-7
        cost += delta/lim
    pool = np.flatnonzero(keep)
    used = np.zeros(len(d),bool)
    accepted = []
    for k in pool[np.lexsort((j[pool],i[pool],cost[pool]))]:
        if not (used[i[k]] or used[j[k]]):
            used[i[k]]=used[j[k]]=True
            accepted.append(k)
    u,v = i[accepted],j[accepted]
    p = d.iloc[u][["sector","district","built_class","coast"]].reset_index(drop=True)
    p["u"],p["v"],p["distance_m"] = u,v,r[accepted]
    p["block"] = block.to_numpy()[u]
    # Anchor a complete 2 km block to the 5 km square of its centre.
    bx = (p.block//10000*2000+shift+1000)//5000
    by = (p.block%10000*2000+shift+1000)//5000
    p["region"] = bx*10000+by
    return p


def contrasts(p,temps,valid,dates):
    """Apply simultaneous masks before combining same-day overpasses."""
    u,v = p.u.to_numpy(),p.v.to_numpy()
    dates = np.asarray(dates)
    ok = valid[:,u]&valid[:,v]
    z = np.where(ok,temps[:,u].astype(float)-temps[:,v],np.nan)
    if not np.isfinite(z[ok]).all():
        raise ValueError("Invalid temperature")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="All-NaN slice encountered")
        return pd.DataFrame({day:np.nanmedian(z[dates==day],axis=0) for day in np.unique(dates)})


def boot_blocks(blocks,regions,reps):
    """Resample regions and retain each selected block once per draw of its region."""
    labels,idx = np.unique(regions,return_inverse=True)
    draws = np.random.default_rng(SEED).integers(len(labels),size=(reps,len(labels)))
    counts = (draws[:,:,None]==np.arange(len(labels))).sum(axis=1)
    order = np.argsort(blocks)
    c = counts[:,idx.ravel()][:,order].cumsum(axis=1)
    n = c[:,-1,None]
    v = np.sort(blocks)
    return (v[(c>(n-1)//2).argmax(axis=1)]+v[(c>n//2).argmax(axis=1)])/2


def boot_dates(arr,groups,reps):
    # Fixed pairs admitted on distinct dates of the original sample. A draw
    # with no observations for a pair contributes no value for that pair.
    rng = np.random.default_rng(SEED+1)
    samples = []
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="All-NaN slice encountered")
        for start in range(0,reps,100):
            draws = rng.integers(arr.shape[1],size=(min(100,reps-start),arr.shape[1]))
            med = np.nanmedian(arr[:,draws],axis=2)
            samples.extend(pd.DataFrame(med).groupby(groups).median().median().to_numpy())
    return np.asarray(samples)


def summarize(p,days,reps=2000):
    use = days.count(axis=1)>=3
    q = p.loc[use]
    y = days.loc[use].dropna(axis=1,how="all")
    result = dict(matched=len(p),pairs=len(q),blocks=q.block.nunique(),regions=q.region.nunique(),
                  dates=y.shape[1],support=False,consistent=False)
    if q.empty:
        return result
    block = y.median(axis=1).groupby(q.block).median()
    regions = q.groupby("block").region.first()
    result.update(delta=block.median(),positive=(block>0).sum(),pair_days=y.count(axis=1).median())
    if len(block)<10 or len(q)<30 or len(set(regions))<5:
        return result
    space = boot_blocks(block.to_numpy(),regions.to_numpy(),reps)
    time = boot_dates(y.to_numpy(),q.block.to_numpy(),reps)
    dropped = []
    for day in y:
        cut = y.drop(columns=day)
        kept = cut[cut.count(axis=1)>=3]
        dropped.append(kept.median(axis=1).groupby(q.block).median().median())
    s,t = np.quantile(space,[.025,.975]),np.quantile(time,[.025,.975])
    jack = [block.drop(i).median() for i in block.index]
    result.update(support=True,space_lo=s[0],space_hi=s[1],date_lo=t[0],date_hi=t[1],
                  drop_day_min=np.min(dropped),drop_day_max=np.max(dropped),
                  drop_block_min=min(jack),drop_block_max=max(jack),valid_draws=np.isfinite(time).sum(),
                  consistent=bool(s[0]>0 and t[0]>0 and min(jack)>0 and np.min(dropped)>0))
    return result


def assess(d,year,spec,p,days):
    metrics,balance = [],[]
    valid = days.count(axis=1)>=3
    for sector in ("NORTH","SOUTH"):
        for label in ("all","sparse","mixed","dense","built10"):
            mask = p.sector==sector
            if label!="all":
                mask &= p.built_class!="sparse" if label=="built10" else p.built_class==label
            pars = dict(year=year,spec=spec,sector=sector,group=label)
            metrics.append({**pars,**summarize(p[mask],days[mask])})
            q = p.loc[mask & valid]
            if q.empty:
                continue
            for k in COVARS:
                if k not in d:
                    continue
                a,b = d[k].to_numpy(float)[q.u],d[k].to_numpy(float)[q.v]
                ok = np.isfinite(a+b)
                if not ok.any():
                    continue
                a,b = a[ok],b[ok]
                sd = np.sqrt((a.var()+b.var())/2)
                balance.append({**pars,"covariate":k,"n":len(a),"low":a.mean(),"high":b.mean(),
                                "mean_abs_diff":abs(a-b).mean(),"max_abs_diff":abs(a-b).max(),
                                "smd":(a-b).mean()/sd if sd>0 else np.nan})
    return metrics,balance
