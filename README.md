# 🧬 CRISPR sgRNA Optimizer

**Live Demo:** [Click here to launch the application](https://crisprsgrnaoptimizer-fphqpwsvxozeuxci9kvvam.streamlit.app)

> Computational tool for designing and ranking guide RNAs for CRISPR-Cas9 gene editing.
> Built for **Mandrake Bioworks** — Computational Biology Project.

---

## Quick Start

```bash
# 1. Enter project
cd crispr_sgrna_optimizer

# 2. Create virtual environment
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate

# 3. Install dependencies
pip install -r requirements.txt

# 4. Launch app
streamlit run app.py
```

---

## Project Structure

```
crispr_sgrna_optimizer/
│
├── app.py                      ← Streamlit UI entry point
├── requirements.txt
├── README.md
│
├── pipeline/
│   ├── __init__.py             ← FASTA parser + DNA validator
│   ├── pam_detection.py        ← Multi-Cas PAM site detection
│   ├── scoring.py              ← 5-factor scoring engine
│   ├── off_target.py           ← Off-target risk assessment
│   └── primer_design.py        ← Validation primer designer (bonus tool)
│
├── data/
│   └── samples/
│       ├── example_single.fasta
│       └── example_batch.fasta
│
└── .vscode/
    ├── settings.json
    └── launch.json             ← Press F5 to run Streamlit
```

---

## Features

| # | Feature | Module |
|---|---------|--------|
| 1 | **Multi-Cas PAM Detection** — SpCas9 `NGG`, SaCas9 `NNGRRT`, Cas12a `TTTV` | `pam_detection.py` |
| 2 | **Advanced 5-Factor Scoring** — GC, seed region, homopolymer, self-comp, positional | `scoring.py` |
| 3 | **Off-Target Risk Assessment** — seed risk, repeat elements, regulatory motifs | `off_target.py` |
| 4 | **Batch FASTA Processing** — multi-sequence upload with per-sequence top hits | `app.py` Tab 2 |
| 5 | **Interactive Sequence Viewer** — colour-coded A/T/G/C + guide/PAM highlights | `app.py` Tab 1 |
| 6 | **Validation Primer Designer** — T7E1/TIDE/Sanger primers (bonus tool) | `primer_design.py` |
| 7 | **CSV Export** — download full scored results | `app.py` |

---

## Scoring Methodology

### Composite Score (0–100)

| Factor | Weight | Rationale |
|--------|--------|-----------|
| GC Content | 25 % | Ideal 40–65 %; extremes reduce efficiency |
| Seed Region (3′ 12 bp) | 30 % | Most critical for Cas9 binding specificity |
| Homopolymer | 15 % | TTTT terminates Pol-III transcription |
| Self-Complementarity | 15 % | Hairpins prevent guide loading |
| Positional Weights | 15 % | Doench Rule Set 2 inspired |

### Off-Target Risk (0–100)

| Factor | Weight | Description |
|--------|--------|-------------|
| Seed Region Risk | 50 % | AT-rich seeds → non-specific binding |
| Repetitive Elements | 30 % | Low-complexity / dinucleotide repeat detection |
| Regulatory Motifs | 20 % | TATA-box, splice sites, poly-A signal homology |

---

## Future Extensions

- Integrate **Cas-OFFinder** for genome-wide off-target enumeration
- **ML-based scoring** (CNN trained on DeepCRISPR datasets)
- **RNA secondary structure** prediction via LinearFold
- **HDR template designer** for precise knock-in editing
- **AlphaFold accessibility** overlay for chromatin context scoring

---

## References

1. Doench JG et al. (2016) *Nat Biotechnol* — Optimized sgRNA design
2. Hsu PD et al. (2013) *Nat Biotechnol* — DNA targeting specificity of Cas9
3. Ran FA et al. (2013) *Nat Protoc* — CRISPR-Cas9 genome engineering
4. Kim HK et al. (2019) *Nat Biotechnol* — DeepSpCas9 activity prediction
