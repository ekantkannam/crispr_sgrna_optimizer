"""
primer_design.py
────────────────
Bonus Tool: Validation Primer Designer

Designs PCR primer pairs flanking a CRISPR cut site for:
  • T7 Endonuclease I (T7E1) assay
  • TIDE / ICE indel analysis
  • Sanger sequencing confirmation

Criteria:
  Length  : 18 – 24 bp
  Tm      : 55 – 65 °C  (Wallace rule)
  GC      : 40 – 60 %
  Amplicon: 400 – 800 bp  (optimal for T7E1 / Sanger)
  No 3′ TTT, GGG, CCC, AAA
"""

from typing import Dict, Optional


def _tm(seq: str) -> float:
    """Wallace rule: Tm = 2·(A+T) + 4·(G+C)."""
    seq = seq.upper()
    return 2 * (seq.count("A") + seq.count("T")) + 4 * (seq.count("G") + seq.count("C"))


def _gc(seq: str) -> float:
    seq = seq.upper()
    return (seq.count("G") + seq.count("C")) / len(seq) * 100


def _bad_3prime(seq: str) -> bool:
    end = seq[-3:].upper()
    return end in ("GGG", "CCC", "TTT", "AAA") or seq.upper().endswith("TTTT")


def _find_primer(region: str, target_len: int = 20,
                 tm_min=55.0, tm_max=65.0,
                 gc_min=40.0, gc_max=60.0) -> Optional[Dict]:
    """Slide over region to find best primer starting from position 0."""
    best, best_score = None, -1.0
    for length in range(target_len - 2, min(target_len + 6, len(region) + 1)):
        cand = region[:length]
        tm = _tm(cand)
        gc = _gc(cand)
        if tm_min <= tm <= tm_max and gc_min <= gc <= gc_max and not _bad_3prime(cand):
            score = 100 - abs(tm - 60) * 2 - abs(gc - 50) * 0.5
            if score > best_score:
                best_score = score
                best = {
                    "sequence": cand,
                    "length":   length,
                    "tm_C":     round(tm, 1),
                    "gc_pct":   round(gc, 1),
                    "score":    round(score, 1),
                }
    return best


def _rev_comp(seq: str) -> str:
    c = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
    return "".join(c.get(b, "N") for b in reversed(seq.upper()))


def design_primers(genomic_seq: str, cut_site: int,
                   flank: int = 300, target_len: int = 20) -> Dict:
    """
    Design a forward + reverse primer pair flanking a CRISPR cut site.

    Parameters
    ----------
    genomic_seq : Full genomic sequence
    cut_site    : 0-based index of the cut position
    flank       : bp upstream/downstream to search
    target_len  : desired primer length

    Returns dict with forward_primer, reverse_primer, amplicon details.
    """
    seq = genomic_seq.upper()
    n   = len(seq)

    # Search windows (leave ≥ 50 bp buffer around cut site)
    fwd_region = seq[max(0, cut_site - flank): max(0, cut_site - 50)]
    rev_region = seq[min(n, cut_site + 50):    min(n, cut_site + flank)]

    fwd = None
    for start in range(0, max(1, len(fwd_region) - target_len), 5):
        result = _find_primer(fwd_region[start:], target_len)
        if result:
            abs_start = max(0, cut_site - flank) + start
            result["genomic_start"] = abs_start
            result["genomic_end"]   = abs_start + result["length"]
            fwd = result
            break

    rev = None
    rev_base = min(n, cut_site + 50)
    for start in range(max(0, len(rev_region) - target_len),
                       max(-1, len(rev_region) - target_len - 120), -5):
        if start < 0:
            break
        rc_cand = _rev_comp(rev_region[start: start + target_len + 5])
        result  = _find_primer(rc_cand, target_len)
        if result:
            result["genomic_start"] = rev_base + start
            result["genomic_end"]   = rev_base + start + result["length"]
            rev = result
            break

    amp_size = (rev["genomic_end"] - fwd["genomic_start"]) if (fwd and rev) else None
    amp_seq  = seq[fwd["genomic_start"]: rev["genomic_end"]] if (fwd and rev) else None
    amp_gc   = round(_gc(amp_seq), 1) if amp_seq else None

    return {
        "forward_primer":    fwd,
        "reverse_primer":    rev,
        "amplicon_size_bp":  amp_size,
        "amplicon_gc_pct":   amp_gc,
        "cut_offset_from_fwd": (cut_site - fwd["genomic_start"]) if fwd else None,
        "assay_note": (
            "✅ Amplicon in ideal range (350–900 bp) for T7E1, TIDE/ICE, and Sanger."
            if amp_size and 350 <= amp_size <= 900
            else "⚠️  Amplicon outside ideal 350–900 bp range — adjust 'flank' parameter."
        ),
    }
