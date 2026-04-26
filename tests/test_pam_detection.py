import pytest
from pipeline.pam_detection import detect_pam_sites

def test_spcas9_forward_strand():
    # A 23bp sequence ending in TGG (an SpCas9 NGG PAM)
    seq = "GTCAGGAGCCCTAGAAACAG TGG".replace(" ", "")
    results = detect_pam_sites(seq, "SpCas9")
    
    assert len(results) >= 1
    assert results[0]["pam"].endswith("GG")
    assert results[0]["strand"] == "+"

def test_spcas9_reverse_strand():
    # A sequence with a CC at the beginning (NGG on the reverse complement)
    seq = "CCA GTCAGGAGCCCTAGAAACAG".replace(" ", "")
    results = detect_pam_sites(seq, "SpCas9")
    
    assert len(results) >= 1
    assert results[0]["strand"] == "-"

def test_no_pam_found():
    # A sequence composed entirely of A and T (no GC for SpCas9)
    seq = "ATATATATATATATATATATATAT"
    results = detect_pam_sites(seq, "SpCas9")
    
    assert len(results) == 0
    assert isinstance(results, list)