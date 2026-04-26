"""
off_target.py
─────────────
Rule-based off-target risk assessment (no reference genome required).

Three heuristic factors:
  1. Seed region risk     (50 %) – AT-rich seeds bind non-specifically
  2. Repetitive elements  (30 %) – low-complexity / dinucleotide repeats
  3. Regulatory motifs    (20 %) – TATA-box, splice sites, poly-signals

For production: wrap Cas-OFFinder or CRISPOR via subprocess for
genome-wide off-target enumeration.
"""

from typing import Dict, List
from pipeline.scoring import gc_content


def seed_risk(protospacer: str, seed_len: int = 12) -> float:
    """AT-rich seed → higher non-specific binding (returns 0–1 risk)."""
    seed = protospacer[-seed_len:].upper()
    gc = gc_content(seed)
    if gc < 0.30:
        return 0.80
    elif gc > 0.75:
        return 0.60
    return round(0.20 + abs(gc - 0.5) * 0.80, 3)


def repeat_risk(protospacer: str) -> float:
    """Low-complexity or dinucleotide repeat detection."""
    seq = protospacer.upper()
    max_freq = max(seq.count(nt) for nt in "ATGC") / len(seq)
    if max_freq > 0.65:
        return 0.80
    for di in ["AT", "TA", "GC", "CG", "AC", "GT"]:
        if seq.count(di * 4) >= 1:
            return 0.70
    return round(max_freq * 0.5, 3)


def motif_risk(protospacer: str) -> float:
    """Similarity to common regulatory signals."""
    risk = 0.0
    seq = protospacer.upper()
    for motif in ["TATAAA", "GTAAGT", "CAGGT", "TTTTTT", "AAAAAA", "CCCCCC", "GGGGGG"]:
        if motif in seq:
            risk += 0.15
    return round(min(1.0, risk), 3)


def overall_off_target_risk(protospacer: str) -> Dict:
    """Composite off-target risk dict with label."""
    sr = seed_risk(protospacer)
    rr = repeat_risk(protospacer)
    mr = motif_risk(protospacer)
    composite = 0.50 * sr + 0.30 * rr + 0.20 * mr

    label = ("🟢 Low" if composite < 0.25 else
             "🟡 Medium" if composite < 0.55 else
             "🔴 High")

    return {
        "seed_risk":             round(sr, 3),
        "repeat_risk":           round(rr, 3),
        "motif_risk":            round(mr, 3),
        "off_target_risk_score": round(composite * 100, 1),
        "risk_label":            label,
    }


def annotate_off_targets(candidates: List[Dict]) -> List[Dict]:
    """Add off-target risk fields to each candidate dict in-place."""
    for c in candidates:
        c.update(overall_off_target_risk(c["protospacer"]))
    return candidates
