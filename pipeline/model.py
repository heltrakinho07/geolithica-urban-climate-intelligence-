import argparse
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import LinearRegression
from sklearn.ensemble import RandomForestRegressor,HistGradientBoostingRegressor
from sklearn.metrics import mean_squared_error,mean_absolute_error,r2_score
from sklearn.inspection import permutation_importance
from sklearn.base import clone
from pipeline.common import FEATURES
def groups(df,block=2000):
    return (np.floor(df.x/block).astype(int).astype(str)+":"+np.floor(df.y/block).astype(int).astype(str))
def metrics(y,p):
    return {"rmse":float(np.sqrt(mean_squared_error(y,p))),"mae":float(mean_absolute_error(y,p)),"r2":float(r2_score(y,p)),"bias":float(np.mean(p-y)),"n":len(y)}
def main():
    p=argparse.ArgumentParser();p.add_argument("--block",type=int,default=2000);a=p.parse_args()
    files=[f for f in Path("data/raw").glob("climate_*_samples.csv") if "_l8_" not in f.name]
    if not files:raise SystemExit("No sample exports found.")
    df=pd.concat([pd.read_csv(f) for f in files],ignore_index=True).replace([np.inf,-np.inf,-9999],np.nan).dropna(subset=FEATURES+["LST","x","y","year"])
    train=df[df.year<=2023];test=df[df.year>=2024]
    if len(test)<2 or groups(train,a.block).nunique()<5:raise SystemExit("Require historical spatial blocks and independent temporal test.")
    models={"linear":LinearRegression(),"rf":RandomForestRegressor(n_estimators=150,random_state=42,n_jobs=-1,min_samples_leaf=5),"boosting":HistGradientBoostingRegressor(random_state=42)}
    rows=[];pred=[];importance=[]
    for name,base in models.items():
        for fold,(i,j) in enumerate(GroupKFold(5).split(train,groups=groups(train,a.block))):
            tr,va=train.iloc[i],train.iloc[j];m=clone(base).fit(tr[FEATURES],tr.LST);y=m.predict(va[FEATURES]);rows.append({"model":name,"split":"spatial","fold":fold,**metrics(va.LST,y)})
        m=clone(base).fit(train[FEATURES],train.LST);y=m.predict(test[FEATURES]);rows.append({"model":name,"split":"temporal","fold":0,**metrics(test.LST,y)})
        pred.append(test[["x","y","year","season","LST"]].assign(model=name,prediction=y))
        pi=permutation_importance(m,test[FEATURES],test.LST,n_repeats=5,random_state=42,scoring="neg_mean_absolute_error")
        importance.extend({"model":name,"feature":f,"importance":v} for f,v in zip(FEATURES,pi.importances_mean))
    out=Path("results");out.mkdir(exist_ok=True);pd.DataFrame(rows).to_csv(out/f"metrics_{a.block}.csv",index=False);pd.concat(pred).to_csv(out/f"predictions_{a.block}.csv",index=False);pd.DataFrame(importance).to_csv(out/f"importance_{a.block}.csv",index=False)
if __name__=="__main__":main()
