"""12D: fit spatial lags of X, never of observed temperature."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.linear_model import LinearRegression, Ridge
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from pipeline.drivers_models import BASE, LCZ
from pipeline.spatial_features import weather
from pipeline.transfer_models import response, split

TRAIN = (2023,2025)
TEST = (2024,2022,2026)
LINEAR = BASE+LCZ+["ndmi"]
LOCAL = LINEAR+["log_density","building_h"]
LAGS = ["W_ndmi","W_fraction","W_density","W_height","SD_height"]
SPATIAL = LOCAL+[k+"500" for k in LAGS]
MODELS = {"OLS":LINEAR, "ridge":LINEAR, "local":LOCAL, "SLX500":SPATIAL,
          "SLX1000":LOCAL+[k+"1000" for k in LAGS]}
EXTENSIONS = {"albedo":["albedo"],"et":["et"],"soil":["soil"],"wind":["onshore","change"]}


def partition(data,sector,width,fold):
    if width==5000 or sector=="NORTH":
        return split(data,sector,fold)
    xy = data[["x","y"]].to_numpy()
    a,b = (xy//width).T
    south = (data.sector=="SOUTH").to_numpy()
    test = south & ((a+2*b)%4==fold)
    if not test.any():
        raise ValueError("No test territory")
    dist = cKDTree(xy[test]).query(xy)[0]
    train = south & (dist>=2000)
    return train,test,dist[train].min() if train.any() else np.nan


def estimate(train, test, columns, ols=False):
    if "target" in columns or "observed" in columns:
        raise ValueError("Response used as predictor")
    modal = "zone"+str(train.lcz.mode().iloc[0])
    x, y = train[columns].to_numpy(float), train.target.to_numpy()
    t = test[columns].to_numpy(float)
    if not np.isfinite(x).all() or not np.isfinite(t).all():
        raise ValueError("Missing covariates")
    keep = (np.ptp(x,axis=0)>0) & (np.array(columns)!=modal)
    x,t = x[:,keep],t[:,keep]
    if ols:
        return LinearRegression().fit(x,y).predict(t)
    scale = StandardScaler().fit(x)
    model = Ridge(alpha=.01*len(x),solver="svd").fit(scale.transform(x),y)
    return model.predict(scale.transform(t))


def parts(study, land, normal, sector, width, fold):
    train, test, nearest = partition(study[2025][0],sector,width,fold)
    if (train & test).any() or nearest < 2000:
        raise ValueError("Spatial leakage")
    result, inventory, reference = {},[],[]
    for year in TRAIN+TEST:
        data,p,met = study[year]
        dates = [item["date"] for item in p.passes]
        if len(set(i["pass_id"] for i in p.passes)) != len(dates):
            raise ValueError("Repeated Landsat passage")
        active = train if year in TRAIN else test
        valid = p.valid("PRIMARY")[:,land]
        temp = np.where(valid,p.lst[:,land],np.nan)
        y,_,_,n,records = response(temp,dates,train)
        admitted = np.array([v[1] for v in records])
        params = {"sector":sector,"width":width,"fold":fold,"year":year}
        for scene,(count,ok,centre) in zip(p.passes,records,strict=True):
            reference.append({**params,"pass_id":scene["pass_id"],"reference_c":centre,
                              "observed":count,"land":int(train.sum()),"admitted":ok})
        eligible = active & data.complete.to_numpy() & np.isfinite(y)
        part = data.loc[eligible].copy()
        if width==5000:
            for k, v in weather(dates,admitted,valid,*met,normal).items():
                part[k] = v[eligible]
        part["target"],part["days"] = y[eligible],n[eligible]
        for i,k in enumerate(LCZ):
            part[k] = part.lcz.eq(i).astype(int)
        part["fold"],part["width"] = fold,width
        part["centre"] = part.index
        result[year] = part
        inventory.append({**params,"land":int(active.sum()),"thermal":int((active & np.isfinite(y)).sum()),
                          "optical_thermal":len(part),"nearest_m":nearest})
    return pd.concat([result[y] for y in TRAIN],ignore_index=True),pd.concat(
        [result[y] for y in TEST],ignore_index=True),inventory,reference


def evaluate(pop,study,land,normal,prior):
    shared = list(dict.fromkeys(sum(MODELS.values(),[])))
    main, extensions, sizes, support, refs, checks = [],[],[],[],[],[]
    settings = [("SOUTH",width,fold) for width in (5000,3000,8000) for fold in range(4)]
    for sector,width,fold in settings+[("NORTH",5000,-1)]:
        params = {"sector":sector,"width":width,"fold":fold}
        fit,hold,rows,ref = parts(study,land,normal,sector,width,fold)
        sizes.extend(rows)
        refs.extend(ref)
        if set(fit.centre) & set(hold.centre):
            raise ValueError("Repeated location across years")
        if width==5000:
            old = prior[(prior.sector==sector)&(prior.fold==fold)]
            known = hold[hold.year!=2024]
            x = known.merge(old,on=["year","x","y"],validate="1:1")
            if len(x)!=len(old) or len(x)!=len(known):
                raise ValueError("12C support changed")
            np.testing.assert_allclose(x.target, x.old_target, atol=1e-6,rtol=0)
            delta = abs(estimate(fit,x,LINEAR,True)-x.OLS_ndmi)
            if delta.max()>1e-6:
                raise ValueError("12C OLS mismatch")
            checks.append({**params,"cells":len(x),"max_abs_error":delta.max()})
        for extra, cols in {"main":[],**(EXTENSIONS if width==5000 else {})}.items():
            base = shared if extra=="main" else SPATIAL
            train = fit.dropna(subset=base+cols)
            test = hold.dropna(subset=base+cols).copy()
            trained = all((train.year==y).sum()>=100 for y in TRAIN)
            for year in TRAIN+TEST:
                target = train if year in TRAIN else test
                rows = target[target.year==year]
                native = {"soil":"era_id","wind":"era_id"}.get(extra,extra+"_id")
                support.append({**params,"comparison":extra,"year":year,"cells":len(rows),
                                "native":rows[native].nunique() if extra!="main" else None,
                                "trained":trained,"enough":trained and len(rows)>=100})
            if not trained or test.empty:
                continue
            if extra=="main":
                for model,variables in MODELS.items():
                    test[model] = estimate(train,test,variables,model=="OLS")
                main.append(test[["sector","year","width","fold","x","y","days","coast","district",
                                  "target",*MODELS]])
            else:
                test["paired"] = estimate(train,test,SPATIAL)
                test["extended"] = estimate(train,test,SPATIAL+cols)
                test["comparison"] = extra
                extensions.append(test[["sector","year","fold","x","y","target","comparison","paired","extended"]])
        print(sector,width,fold,len(fit),len(hold),flush=True)
    return (pd.concat(main,ignore_index=True),pd.concat(extensions,ignore_index=True),
            {"splits":pd.DataFrame(sizes),"support":pd.DataFrame(support),
             "references":pd.DataFrame(refs),"reproduction":pd.DataFrame(checks)})
