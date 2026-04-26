import pytest
from pipeline.scoring import gc_content, rank_sgrnas

def test_gc_content_calculation():
    # 50% GC
    assert gc_content("ATGCATGC") == 0.5
    # 100% GC
    assert gc_content("GGCCGGCC") == 1.0
    # 0% GC
    assert gc_content("ATATATAT") == 0.0
    
def test_homopolymer_penalty():
    # Mock data to feed into the ranker
    mock_sites = [
        {"protospacer": "GTCAGGAGCCCTAGAAACAG", "pam": "TGG", "strand": "+", "position": 10}, # Good guide
        {"protospacer": "GTCAGGATTTTAGAAACAGA", "pam": "CGG", "strand": "+", "position": 35}  # Bad guide (TTTT)
    ]
    
    ranked = rank_sgrnas(mock_sites)
    
    # Sort them by composite score descending just to be sure
    ranked.sort(key=lambda x: x["composite_score"], reverse=True)
    
    # The first guide should NOT have the TTTT run
    assert "TTTT" not in ranked[0]["protospacer"]
    
    # The second guide should have a heavily penalized homopolymer score
    assert ranked[1]["homopolymer_score"] < ranked[0]["homopolymer_score"]