"""12D paired inference and diagnostics, conditional on observed test support."""
import numpy as np
import pandas as pd

from pipeline.drivers_models import metrics, SEED
from pipeline.spatial_regression import MODELS
from pipeline.transfer_spatial import moran, rook, variogram


def paired(xy,y,baseline,predicted,size,repetitions=2000):
    _,ids = np.unique(xy//size,axis=0,return_inverse=True)
    ids=ids.ravel()
    n=np.bincount(ids)
    loss=abs(predicted-y)
    gain=abs(baseline-y)-loss
    draw=np.random.default_rng(SEED+size).integers(len(n),size=(repetitions,len(n)))
    counts=n[draw].sum(axis=1)
    def interval(v):
        z=np.bincount(ids,weights=v)[draw].sum(axis=1)/counts
        return np.quantile(z,[.025,.975])
    lo,hi=interval(gain)
    low,high=interval(loss)
    return {"bootstrap_m":size,"regions":len(n),"regions30":int((n>=30).sum()),
            "gain":gain.mean(),"gain_lo":lo,"gain_hi":hi,"mae_lo":low,"mae_hi":high}


def gate(decision):
    return (decision.complete & (decision.pct>=50) & (decision.regions30>=10)
            & (decision.gain>=.05) & (decision.lo5>0) & (decision.lo10>0)
            & (decision.r2>0) & (decision.I_new < decision.I_base)
            & (decision.gain22>0) & (decision.gain26>0))


def process(pop,d,ext,support,prior):
    scores,intervals,curves,areas,spatial=[],[],[],[],[]
    if d.duplicated(["year","width","x","y"]).any() or ext.duplicated(
            ["year","comparison","x","y"]).any():
        raise ValueError("Duplicate test locations")
    def describe(g,sector,year,width,comp,models,ref):
        key={"sector":sector,"year":year,"width":width,"comparison":comp}
        xy=g[["x","y"]].to_numpy()
        y=g.target.to_numpy()
        edges=rook(xy)
        s=support[(support.sector==sector)&(support.width==width)&(support.comparison==comp)]
        parts=4 if sector=="SOUTH" else 1
        complete=(s.loc[s.year.isin([2023,2025,year]),"enough"].all()
                  and g.fold.nunique()==parts)
        for model in models:
            pars={**key,"model":model}
            pred=g[model].to_numpy()
            errors=pred-y
            scores.append({**pars,"complete":bool(complete),"pct":100*len(g)/(pop.sector==sector).sum(),
                           **metrics(y,pred)})
            permutations=999 if comp=="main" and year==2024 and width==5000 and model in ("OLS","SLX500") else 0
            spatial.append({**pars,**moran(errors,edges,permutations)})
            if model!=ref:
                for size in (5000,10000):
                    intervals.append({**pars,"reference":ref,**paired(xy,y,g[ref].to_numpy(),pred,size)})
            if comp=="main" and width==5000 and model in ("OLS","SLX500"):
                curves.extend({**pars,**line} for line in variogram(xy,errors))
    for (sector,year,width),g in d.groupby(["sector","year","width"]):
        describe(g,sector,year,width,"main",list(MODELS),"OLS")
    for (sector,year,comp),g in ext.groupby(["sector","year","comparison"]):
        describe(g,sector,year,5000,comp,["paired","extended"],"paired")
    full = d[d.width==5000].copy()
    a=prior[prior.year==2022].merge(prior[prior.year==2026],on=["x","y","sector"],validate="1:1")
    a["history"]=np.select([(a.error_x < -1)&(a.error_y < -1),(a.error_x > 1)&(a.error_y > 1)],
                           ["under","over"],default="other")
    full=full.merge(a[["x","y","sector","history"]],on=["x","y","sector"],how="left",validate="m:1")
    full["history"]=full.history.fillna("unavailable")
    full["region"]=full.x//5000*10000+full.y//5000
    for label in ("coast","district","history","region"):
        for (sector,year,group),part in full.groupby(["sector","year",label]):
            for model in ("OLS","SLX500"):
                areas.append({"sector":sector,"year":year,"group":label,"value":group,"model":model,
                              **metrics(part.target.to_numpy(),part[model].to_numpy())})
    scores,ci,spatial=map(pd.DataFrame,(scores,intervals,spatial))
    decisions=[]
    for sector in ("NORTH","SOUTH"):
        def main(t):
            return t[(t.sector==sector)&(t.width==5000)&(t.comparison=="main")]
        row=main(scores).query("year==2024 and model=='SLX500'").iloc[0]
        gain=main(ci).query("model=='SLX500'").set_index(["year","bootstrap_m"])
        residual=main(spatial).query("year==2024").set_index("model")
        decisions.append({"sector":sector,"pct":row.pct,"complete":main(scores).complete.all(),
                          "regions30":gain.loc[(2024,5000),"regions30"],"r2":row.r2,
                          "gain":gain.loc[(2024,5000),"gain"],"lo5":gain.loc[(2024,5000),"gain_lo"],
                          "lo10":gain.loc[(2024,10000),"gain_lo"],"I_new":residual.loc["SLX500","I"],
                          "I_base":residual.loc["OLS","I"],"gain22":gain.loc[(2022,5000),"gain"],
                          "gain26":gain.loc[(2026,5000),"gain"]})
    dec=pd.DataFrame(decisions)
    dec["meets_criteria"]=gate(dec)
    return {"scores":scores,"intervals":ci,"moran":spatial,"variogram":pd.DataFrame(curves),
            "areas":pd.DataFrame(areas),"decision":dec}
