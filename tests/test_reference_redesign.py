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


def test_expansion_keeps_all_wrs_rows_only_for_passes_with_urban_support():
    from types import SimpleNamespace

    from pipeline.reference_expansion import _pilot_selection

    land = np.array([True, False])
    context = SimpleNamespace(sectors=lambda: {"NORTH": land}, vector=lambda mask: mask)
    original = [
        {"pass_id": "selected", "scenes": ["urban_row"]},
        {"pass_id": "excluded", "scenes": ["without_urban_support"]},
    ]
    expanded = [
        {"pass_id": "selected", "scenes": ["urban_row", "expanded_rural_row"]},
        {"pass_id": "excluded", "scenes": ["without_urban_support"]},
        {"pass_id": "rural_only", "scenes": ["rural_without_urban_passage"]},
    ]
    period = SimpleNamespace(
        passes=original,
        valid=lambda scenario: np.array([[True, True], [False, True]]),
    )
    selected = _pilot_selection(context, land, period, expanded)
    assert [entry["pass_id"] for entry in selected["NORTH", "PRIMARY"]] == ["selected"]
    assert selected["NORTH", "PRIMARY"][0]["scenes"] == ["urban_row", "expanded_rural_row"]
