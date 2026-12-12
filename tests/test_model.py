import pandas as pd
from pipeline.model import groups,metrics
def test_blocks():
    df=pd.DataFrame({"x":[0,100,2100],"y":[0,100,100]})
    g=groups(df)
    assert g.iloc[0]==g.iloc[1] and g.iloc[0]!=g.iloc[2]
def test_metrics():
    m=metrics(pd.Series([1.,2.,3.]),[1.,2.,3.])
    assert m["rmse"]==0 and m["r2"]==1
