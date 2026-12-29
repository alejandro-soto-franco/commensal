import pytest
from commensal import survival

def test_complete_sample_rescales():
    assert survival.rescale_uncensored([(1,True),(2,True),(5,True),(8,True)],20.0)==[5.,10.,25.,40.]

def test_censored_record_is_not_an_event():
    assert survival.rescale_uncensored([(8,True)]*4,12.)==[12.]*4
    with pytest.raises(ValueError,match="incomplete lifetime"):
        survival.rescale_uncensored([(8,True),(8,False)],12.)
