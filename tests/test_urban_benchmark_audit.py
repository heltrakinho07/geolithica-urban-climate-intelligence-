import numpy as np
from pipeline.urban_benchmark_audit import variants,support_summary
from pipeline.thermal_passages import Period

def test_fraction_threshold_and_missing_support():
    land=np.ones(4,bool);old=np.array([1,0,0,0],bool)
    wc=np.array([.6,.25,.12,.8]);dw=np.array([.7,.1,.15,.8])
    good=np.ones(4);partial=np.array([1.,1.,1.,.5])
    m=variants(land,old,wc,dw,good,partial)
    assert m["DW2025_10"].tolist()==[True,True,True,False]
    assert m["BOTH_50"].tolist()==[True,False,False,False]
    assert np.array_equal(m["LEGACY"],old)

def test_small_urban_target_is_not_reportable_and_dates_deduplicated():
    urban=np.arange(203)<3;rural=~urban
    tier=np.full((4,203),3,dtype=np.uint8)
    p=Period(2025,"cool",[],[{"date":d} for d in ["2025-06-01","2025-06-01","2025-06-09","2025-06-17"]],
             tier,np.zeros_like(tier),np.zeros_like(tier,float))
    s=support_summary(p,"PRIMARY",urban,rural,np.arange(203)//50)
    assert s["paired_dates"]==3 and s["supported_cells"]==3
    assert s["coverage_pct"]==100 and not s["reporting_gate"]
