"""
Pipeline package  —  FASTA parser + DNA validator
"""
from typing import List, Tuple


def parse_fasta(text: str) -> List[Tuple[str, str]]:
    """Parse multi-FASTA text into list of (name, sequence) tuples."""
    records = []
    current_name = None
    current_seq: List[str] = []

    for line in text.strip().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_name is not None:
                records.append((current_name, "".join(current_seq)))
            current_name = line[1:].split()[0]
            current_seq = []
        else:
            current_seq.append(line.upper())

    if current_seq:
        records.append((current_name or "Input_Sequence", "".join(current_seq)))

    return records


def validate_dna(seq: str) -> Tuple[bool, str]:
    """Validate and clean a DNA string. Returns (ok, cleaned_or_error)."""
    seq = seq.upper().replace(" ", "").replace("\n", "")
    invalid = set(seq) - set("ATGCN")
    if invalid:
        return False, f"Invalid characters: {', '.join(sorted(invalid))}"
    if len(seq) < 23:
        return False, "Sequence too short (minimum 23 bp)."
    return True, seq
