import numpy as np
import pytest
from pipeline.reference_redesign import agreement, native_pair, simultaneous, environmental_review, MARGINS
from pipeline.thermal_passages import L2SP, EMISSIVITY, NATIVE

def test_native_requires_all_three_flags():
    flags=np.array([[L2SP,L2SP|NATIVE,L2SP|EMISSIVITY|NATIVE]],dtype=np.uint8)
    assert native_pair(flags).tolist()==[[False,False,True]]

def test_aster_agreement_excludes_unobserved():
    a=np.array([False,True,False,True,False])
    result=agreement(a,np.array([0,0,1,1,0]),np.array([1,1,1,1,0]),np.ones(5,bool))
    assert result=={"cells_with_l2sp":4,"aster_missing_native_missing":1,
                    "aster_present_native_missing":1,"aster_missing_native_present":1,
                    "aster_present_native_present":1}

def test_pair_requires_rural_minimum_and_urban_same_pass():
    urban=np.arange(202)<2
    rural=np.arange(202)>=2
    valid=np.ones((3,202),bool);valid[1,:2]=False;valid[2,2:104]=False
    paired,counts=simultaneous(valid,urban,rural)
    assert paired.tolist()==[True,False,False]
    assert counts.tolist()==[200,200,98]

def test_island_alternative_does_not_change_other_sectors():
    domain=np.arange(130)
    bench=domain<100;candidate=~bench
    fields={k:np.ones(130) for k in MARGINS}
    fields["river_km"][candidate]=100
    cover=np.full(130,10)
    assert not environmental_review(fields,cover,bench,candidate,"STRICT","ISLAND")[0]
    assert environmental_review(fields,cover,bench,candidate,"ISLAND_COAST","ISLAND")[0]
    with pytest.raises(ValueError):
        environmental_review(fields,cover,bench,candidate,"ISLAND_COAST","NORTH")
