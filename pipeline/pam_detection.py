"""
pam_detection.py
────────────────
Detects valid PAM sites for multiple Cas proteins and returns
protospacer candidates ready for scoring.

Supported systems:
  SpCas9   – NGG    (3′ PAM)
  SaCas9   – NNGRRT (3′ PAM)
  Cas12a   – TTTV   (5′ PAM)
"""

import re
from typing import Dict, List

# ── Cas protein configurations ────────────────────────────────────────────
CAS_CONFIGS: Dict[str, Dict] = {
    "SpCas9": {
        "pam":          "NGG",
        "pam_position": "3prime",
        "guide_length": 20,
        "description":  "Most widely used; high efficiency across many cell types",
    },
    "SaCas9": {
        "pam":          "NNGRRT",
        "pam_position": "3prime",
        "guide_length": 21,
        "description":  "Compact; ideal for AAV packaging and in vivo delivery",
    },
    "Cas12a (Cpf1)": {
        "pam":          "TTTV",
        "pam_position": "5prime",
        "guide_length": 23,
        "description":  "Staggered cuts; excellent for gene activation (CRISPRa)",
    },
}

# IUPAC ambiguity codes → regex
_IUPAC = {
    "A": "A", "T": "T", "G": "G", "C": "C",
    "N": "[ATGC]", "R": "[AG]",  "Y": "[CT]",
    "S": "[GC]",  "W": "[AT]",  "K": "[GT]",
    "M": "[AC]",  "B": "[CGT]", "D": "[AGT]",
    "H": "[ACT]", "V": "[ACG]",
}


def _pam_regex(pam: str) -> str:
    return "".join(_IUPAC.get(c, c) for c in pam.upper())


def reverse_complement(seq: str) -> str:
    comp = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
    return "".join(comp.get(b, "N") for b in reversed(seq.upper()))


def detect_pam_sites(sequence: str, cas_type: str = "SpCas9") -> List[Dict]:
    """
    Find all protospacers with a valid PAM for the chosen Cas protein.

    Returns a list of dicts:
        position      – 0-based start of protospacer on given strand
        pam_start     – 0-based PAM start position
        strand        – '+' or '-'
        protospacer   – 20/21/23-mer guide sequence
        pam           – actual PAM sequence found
        cas_type      – Cas protein used
    """
    sequence = sequence.upper().replace(" ", "").replace("\n", "")
    cfg       = CAS_CONFIGS[cas_type]
    pattern   = _pam_regex(cfg["pam"])
    g_len     = cfg["guide_length"]
    p_len     = len(cfg["pam"])
    p_pos     = cfg["pam_position"]
    sites: List[Dict] = []

    def _scan(seq: str, strand: str, seq_len: int):
        for m in re.finditer(f"(?=({pattern}))", seq):
            pam_start = m.start()
            if p_pos == "3prime":
                proto_start = pam_start - g_len
                proto_end   = pam_start
            else:                                # 5prime
                proto_start = pam_start + p_len
                proto_end   = proto_start + g_len

            if proto_start < 0 or proto_end > len(seq):
                continue
            proto = seq[proto_start:proto_end]
            if len(proto) != g_len or not all(c in "ATGC" for c in proto):
                continue

            if strand == "+":
                genomic_pos = proto_start
            else:
                genomic_pos = seq_len - proto_end   # map back to fwd strand

            sites.append({
                "position":    genomic_pos,
                "pam_start":   pam_start if strand == "+" else seq_len - pam_start - p_len,
                "strand":      strand,
                "protospacer": proto,
                "pam":         m.group(1),
                "cas_type":    cas_type,
            })

    seq_len = len(sequence)
    _scan(sequence,                    "+", seq_len)
    _scan(reverse_complement(sequence), "-", seq_len)
    return sites
