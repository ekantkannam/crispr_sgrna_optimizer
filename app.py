"""
app.py  —  CRISPR sgRNA Optimizer
Streamlit entry point.  Run with:  streamlit run app.py
"""

import streamlit as st
import pandas as pd

from pipeline import parse_fasta, validate_dna
from pipeline.pam_detection import detect_pam_sites, CAS_CONFIGS
from pipeline.scoring import rank_sgrnas, gc_content
from pipeline.off_target import annotate_off_targets
from pipeline.primer_design import design_primers
from pipeline.cas_offinder import generate_cas_offinder_input  # <-- NEW IMPORT ADDED HERE

# ── Page config ──────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="CRISPR sgRNA Optimizer",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ── Styling ──────────────────────────────────────────────────────────────────
st.markdown("""
<style>
@import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;600&family=IBM+Plex+Sans:wght@300;400;600&display=swap');

html, body, [class*="css"]  { font-family: 'IBM Plex Sans', sans-serif; }
code, pre, .stCode          { font-family: 'IBM Plex Mono', monospace;  }

.main-title {
    font-size: 2.4rem; font-weight: 600; letter-spacing: -0.02em;
    background: linear-gradient(135deg, #00d4aa, #00a3ff);
    -webkit-background-clip: text; -webkit-text-fill-color: transparent;
    margin-bottom: 0;
}
.subtitle { color: #8892a4; font-size: 1rem; margin-top: -0.3rem; }

.seq-block {
    font-family: 'IBM Plex Mono', monospace; font-size: 0.80rem;
    line-height: 2.0; word-break: break-all;
    background: #0e1117; padding: 1rem; border-radius: 8px;
    border: 1px solid #2d3748;
}
.nt-A { color: #4ade80; } .nt-T { color: #f87171; }
.nt-G { color: #facc15; } .nt-C { color: #60a5fa; }
.nt-PAM   { background:#7c3aed; color:#fff; border-radius:3px; padding:0 2px; }
.nt-GUIDE { background:#164e63; border-radius:3px; padding:0 2px; }

.metric-card {
    background:#1a1f2e; border:1px solid #2d3748; border-radius:10px;
    padding:.8rem 1rem; text-align:center;
}
.metric-label { font-size:.7rem; color:#8892a4; text-transform:uppercase; letter-spacing:.05em; }
.metric-value { font-size:1.5rem; font-weight:600;
                font-family:'IBM Plex Mono',monospace; color:#e2e8f0; }

.primer-box {
    background:#0d1b2a; border:1px solid #1e3a5f; border-radius:8px;
    padding:1rem; font-family:'IBM Plex Mono',monospace;
    font-size:.82rem; color:#93c5fd; letter-spacing:.05em;
}
div[data-testid="stSidebar"] { background:#0e1117; border-right:1px solid #2d3748; }
</style>
""", unsafe_allow_html=True)


# ── Helpers ──────────────────────────────────────────────────────────────────

def colorize_seq(seq: str, guide_ranges=None, pam_ranges=None) -> str:
    guide_ranges = guide_ranges or []
    pam_ranges   = pam_ranges   or []
    html = []
    for i, nt in enumerate(seq.upper()):
        in_pam   = any(s <= i < e for s, e in pam_ranges)
        in_guide = any(s <= i < e for s, e in guide_ranges)
        if in_pam:
            html.append(f'<span class="nt-PAM">{nt}</span>')
        elif in_guide:
            html.append(f'<span class="nt-GUIDE nt-{nt}">{nt}</span>')
        else:
            html.append(f'<span class="nt-{nt}">{nt}</span>')
    return "".join(html)


def run_pipeline(seq: str, cas: str):
    sites = detect_pam_sites(seq, cas)
    if not sites:
        return []
    ranked = rank_sgrnas(sites)
    return annotate_off_targets(ranked)


# ── Sidebar ──────────────────────────────────────────────────────────────────
with st.sidebar:
    st.markdown("## ⚙️ Settings")
    st.markdown("---")

    cas_type = st.selectbox("🔬 Cas Protein", list(CAS_CONFIGS.keys()))
    cfg = CAS_CONFIGS[cas_type]
    st.caption(f"PAM: `{cfg['pam']}` · Guide: `{cfg['guide_length']} bp`")
    st.caption(cfg["description"])
    st.markdown("---")

    max_show   = st.slider("Max results to display",   5,  50,  20)
    min_score  = st.slider("Min composite score",       0,  80,  30)
    risk_filter = st.multiselect(
        "Off-target risk to show",
        ["🟢 Low", "🟡 Medium", "🔴 High"],
        default=["🟢 Low", "🟡 Medium"],
    )
    st.markdown("---")
    st.caption("**CRISPR sgRNA Optimizer**")
    st.caption("Mandrake Bioworks · Computational Biology")


# ── Header ───────────────────────────────────────────────────────────────────
st.markdown('<p class="main-title">🧬 CRISPR sgRNA Optimizer</p>', unsafe_allow_html=True)
st.markdown('<p class="subtitle">Design, score & rank guide RNAs for CRISPR-Cas9 gene editing</p>',
            unsafe_allow_html=True)
st.markdown("---")

# ── Tabs ─────────────────────────────────────────────────────────────────────
tab1, tab2, tab3, tab4 = st.tabs([
    "🔍 Single Sequence",
    "📂 Batch FASTA",
    "🧪 Primer Designer",
    "📘 Methodology",
])


# ════════════════════════════════════════════════════════════════════════════
# TAB 1 – SINGLE SEQUENCE
# ════════════════════════════════════════════════════════════════════════════
with tab1:
    st.subheader("Input DNA Sequence")

    EXAMPLE = (
        "ATGGCTAGCATGACTGGTGGACAGCAAATGGGTCGGGATCTGTACGACGATGACGATAAGGATCCCGGT"
        "ATGGCCATCGAGCAGGTGCACGCCATGGAGAACAACCTGGTCATCGAGGCCATCAAGAAGATCGGCTCC"
        "GGTACCAAGGACGGCGAGCGGATCTTCGAGAAGGTGGTGGACAAGATGGGCTTCAACGTGCAGCAGAAG"
        "TGGTTCGACATCACCAAGCTGCCCAACGTGGTCTTCGGCAAGGCCGACTTCGAGCTGGTGACGGAGAAC"
    )

    col_in, col_meta = st.columns([3, 1])
    with col_in:
        seq_raw = st.text_area(
            "Paste DNA (plain or FASTA format)",
            value=EXAMPLE, height=140,
        )
    with col_meta:
        st.markdown("#### Sequence Info")
        _clean = seq_raw.strip().upper().replace("\n", "")
        if _clean.startswith(">"):
            _clean = "".join(l for l in seq_raw.splitlines() if not l.startswith(">"))
        _l  = len(_clean)
        _gc = round(gc_content(_clean) * 100, 1) if _l else 0
        st.metric("Length (bp)", _l)
        st.metric("GC Content",  f"{_gc} %")

    if st.button("🚀 Run Optimizer", type="primary", use_container_width=True):
        raw = seq_raw
        if raw.strip().startswith(">"):
            raw = "\n".join(l for l in raw.splitlines() if not l.startswith(">"))
        ok, cleaned = validate_dna(raw)
        if not ok:
            st.error(f"Sequence error: {cleaned}")
        else:
            with st.spinner("Detecting PAM sites · Scoring sgRNAs…"):
                results = run_pipeline(cleaned, cas_type)

            if not results:
                st.warning(f"No valid PAM sites found for **{cas_type}** (PAM: `{cfg['pam']}`).")
            else:
                filtered = [r for r in results
                            if r["composite_score"] >= min_score
                            and r["risk_label"] in risk_filter
                            ][:max_show]

                st.success(f"Found **{len(results)}** candidates — "
                           f"showing **{len(filtered)}** after filters.")

                # Summary metrics
                st.markdown("### Summary")
                mc = st.columns(5)
                for col, (lbl, val) in zip(mc, [
                    ("Total Sites", len(results)),
                    ("Showing",     len(filtered)),
                    ("Best Score",  f"{filtered[0]['composite_score']:.1f}" if filtered else "—"),
                    ("Avg GC %",    f"{sum(r['gc_content_pct'] for r in filtered) / max(len(filtered),1):.1f} %" if filtered else "—"),
                    ("Low Risk",    sum(1 for r in filtered if "🟢" in r["risk_label"])),
                ]):
                    with col:
                        st.markdown(
                            f'<div class="metric-card">'
                            f'<div class="metric-label">{lbl}</div>'
                            f'<div class="metric-value">{val}</div></div>',
                            unsafe_allow_html=True,
                        )

                st.markdown("<br>", unsafe_allow_html=True)

                # ── Feature 5: Sequence Viewer ─────────────────────────────
                with st.expander("🗺️ Sequence Viewer — top 5 targets highlighted", expanded=True):
                    top5 = filtered[:5]
                    g_len   = cfg["guide_length"]
                    p_len   = len(cfg["pam"])
                    g_ranges = [(r["position"], r["position"] + g_len) for r in top5]
                    p_ranges = [(r["pam_start"], r["pam_start"] + p_len) for r in top5]
                    disp     = cleaned[:300]
                    html_seq = colorize_seq(disp,
                                            [(s, e) for s, e in g_ranges if s < 300],
                                            [(s, e) for s, e in p_ranges if s < 300])
                    st.markdown(
                        '<div class="seq-block">'
                        '<span style="color:#8892a4;font-size:.75rem;">'
                        'Legend: '
                        '<span class="nt-A">A</span> '
                        '<span class="nt-T">T</span> '
                        '<span class="nt-G">G</span> '
                        '<span class="nt-C">C</span> '
                        '<span class="nt-PAM">PAM</span> '
                        '<span class="nt-GUIDE" style="color:#93c5fd">guide</span>'
                        '</span><br>'
                        + html_seq
                        + ('<br><span style="color:#4a5568">… truncated at 300 bp</span>'
                           if len(cleaned) > 300 else "")
                        + "</div>",
                        unsafe_allow_html=True,
                    )

                # ── Ranked results ─────────────────────────────────────────
                st.markdown("### Ranked sgRNAs")
                for i, r in enumerate(filtered):
                    with st.expander(
                        f"#{i+1}  `{r['protospacer']}`  ·  "
                        f"Score {r['composite_score']:.1f}  ·  {r['risk_label']}  ·  "
                        f"Strand {r['strand']}  ·  Pos {r['position']}",
                        expanded=(i == 0),
                    ):
                        c1, c2, c3 = st.columns(3)
                        with c1:
                            st.markdown("**Score Breakdown**")
                            st.dataframe(pd.DataFrame({
                                "Factor": ["GC Content", "Seed Region", "Homopolymer",
                                           "Self-Comp", "Positional"],
                                "Score":  [r["gc_score"], r["seed_score"],
                                           r["homopolymer_score"], r["self_comp_score"],
                                           r["positional_score"]],
                            }), hide_index=True, use_container_width=True)
                        with c2:
                            st.markdown("**Off-Target Risk**")
                            st.metric("Risk Score",  f"{r['off_target_risk_score']:.1f} / 100")
                            st.metric("Seed Risk",   r["seed_risk"])
                            st.metric("Repeat Risk", r["repeat_risk"])
                            st.metric("Motif Risk",  r["motif_risk"])
                        with c3:
                            st.markdown("**Properties**")
                            st.metric("GC Content",  f"{r['gc_content_pct']} %")
                            st.metric("Melting Tm",  f"{r['melting_temp_C']} °C")
                            st.metric("PAM Found",   r["pam"])
                            st.metric("Strand",      r["strand"])

                # ── Feature 7 & Cas-OFFinder Export ────────────────────────
                st.markdown("---")
                st.markdown("### 📥 Export Results")
                
                # Split into two columns for side-by-side buttons
                col_csv, col_cas = st.columns(2)
                
                with col_csv:
                    cols = ["protospacer", "strand", "position", "pam",
                            "composite_score", "gc_content_pct", "gc_score", "seed_score",
                            "homopolymer_score", "self_comp_score", "positional_score",
                            "melting_temp_C", "off_target_risk_score", "risk_label"]
                    df_exp = pd.DataFrame(filtered)[cols]
                    st.download_button(
                        "⬇️ Download CSV",
                        data=df_exp.to_csv(index=False).encode("utf-8"),
                        file_name=f"sgrna_{cas_type.replace(' ','_')}.csv",
                        mime="text/csv",
                        use_container_width=True,
                    )
                
                # <-- NEW CAS-OFFINDER BUTTON ADDED HERE
                with col_cas:
                    # Generate the text block dynamically using the current PAM 
                    cas_input_text = generate_cas_offinder_input(filtered, pam=cfg["pam"])
                    st.download_button(
                        label="🧬 Download Cas-OFFinder Input",
                        data=cas_input_text,
                        file_name=f"cas_offinder_{cas_type.replace(' ','_')}.txt",
                        mime="text/plain",
                        use_container_width=True,
                    )


# ════════════════════════════════════════════════════════════════════════════
# TAB 2 – BATCH FASTA
# ════════════════════════════════════════════════════════════════════════════
with tab2:
    st.subheader("Batch FASTA Processing")
    st.caption("Upload a multi-FASTA file or paste content directly to process multiple sequences at once.")

    uploaded  = st.file_uploader("Upload .fasta / .fa / .txt", type=["fasta", "fa", "txt"])
    batch_txt = st.text_area(
        "Or paste FASTA content",
        height=180,
        placeholder=">Gene_BRCA1\nATGGATTTATCTGCTCTTCGCGTT...\n>Gene_TP53\nATGGAGGAGCCGCAGTCAGATCC...",
    )

    if st.button("🔄 Process All Sequences", type="primary", use_container_width=True):
        raw_text = (uploaded.read().decode("utf-8") if uploaded
                    else batch_txt.strip())
        if not raw_text:
            st.warning("Please upload a file or paste FASTA content.")
        else:
            records = parse_fasta(raw_text)
            if not records:
                st.error("Could not parse sequences — check FASTA format.")
            else:
                st.info(f"Parsed **{len(records)}** sequence(s)…")
                all_rows, progress = [], st.progress(0)
                for idx, (name, seq) in enumerate(records):
                    ok, cleaned = validate_dna(seq)
                    if not ok:
                        st.warning(f"Skipping `{name}`: {cleaned}")
                        continue
                    for hit in run_pipeline(cleaned, cas_type)[:5]:
                        hit["sequence_id"] = name
                        all_rows.append(hit)
                    progress.progress((idx + 1) / len(records))
                progress.empty()

                if not all_rows:
                    st.error("No valid sgRNAs found.")
                else:
                    st.success(f"**{len(all_rows)}** top candidates across all sequences.")
                    cols = ["sequence_id", "protospacer", "strand", "position",
                            "composite_score", "gc_content_pct",
                            "off_target_risk_score", "risk_label"]
                    df_b = (pd.DataFrame(all_rows)[cols]
                              .sort_values("composite_score", ascending=False))
                    st.dataframe(df_b, use_container_width=True, hide_index=True)
                    st.download_button(
                        "⬇️ Download Batch CSV",
                        data=df_b.to_csv(index=False).encode("utf-8"),
                        file_name="batch_sgrna_results.csv",
                        mime="text/csv",
                    )


# ════════════════════════════════════════════════════════════════════════════
# TAB 3 – PRIMER DESIGNER
# ════════════════════════════════════════════════════════════════════════════
with tab3:
    st.subheader("🧪 Validation Primer Designer")
    st.markdown(
        "Design PCR primers flanking a CRISPR cut site for "
        "**T7E1**, **TIDE / ICE**, and **Sanger sequencing** validation."
    )

    p_seq = st.text_area("Genomic sequence (≥ 600 bp recommended)", height=120,
                         placeholder="Paste the genomic region around your target…")
    pc1, pc2 = st.columns(2)
    with pc1:
        cut_pos = st.number_input("Cut site position (0-based bp)", min_value=0, value=300)
    with pc2:
        flank   = st.number_input("Flanking search window (bp)",  min_value=100,
                                   max_value=600, value=300)

    if st.button("🔬 Design Primers", type="primary", use_container_width=True):
        ok, cleaned_p = validate_dna(p_seq)
        if not ok:
            st.error(f"Sequence error: {cleaned_p}")
        elif int(cut_pos) >= len(cleaned_p):
            st.error("Cut site position exceeds sequence length.")
        else:
            with st.spinner("Designing primers…"):
                res = design_primers(cleaned_p, int(cut_pos), int(flank))
            fwd, rev = res["forward_primer"], res["reverse_primer"]
            if not fwd or not rev:
                st.error("No suitable primers found. Try extending the flank or changing cut position.")
            else:
                cf, cr = st.columns(2)
                for col, label, primer in [(cf, "Forward Primer (→)", fwd),
                                            (cr, "Reverse Primer (←)", rev)]:
                    with col:
                        st.markdown(f"#### {label}")
                        st.markdown(f'<div class="primer-box">{primer["sequence"]}</div>',
                                    unsafe_allow_html=True)
                        st.metric("Length",  f"{primer['length']} bp")
                        st.metric("Tm",      f"{primer['tm_C']} °C")
                        st.metric("GC %",    f"{primer['gc_pct']} %")
                        st.metric("Genomic", f"{primer['genomic_start']}–{primer['genomic_end']}")

                st.markdown("---")
                a1, a2, a3 = st.columns(3)
                with a1: st.metric("Amplicon Size", f"{res['amplicon_size_bp']} bp")
                with a2: st.metric("Amplicon GC %", f"{res['amplicon_gc_pct']} %")
                with a3: st.metric("Cut offset from Fwd", f"{res['cut_offset_from_fwd']} bp")
                st.info(res["assay_note"])

                primer_df = pd.DataFrame([
                    {"Primer": "Forward", "Sequence": fwd["sequence"],
                     "Tm_C": fwd["tm_C"], "GC_pct": fwd["gc_pct"], "Length": fwd["length"]},
                    {"Primer": "Reverse", "Sequence": rev["sequence"],
                     "Tm_C": rev["tm_C"], "GC_pct": rev["gc_pct"], "Length": rev["length"]},
                ])
                st.download_button("⬇️ Download Primer Info",
                                   data=primer_df.to_csv(index=False).encode("utf-8"),
                                   file_name="validation_primers.csv", mime="text/csv")


# ════════════════════════════════════════════════════════════════════════════
# TAB 4 – METHODOLOGY
# ════════════════════════════════════════════════════════════════════════════
with tab4:
    st.subheader("📘 Scoring Methodology")
    st.markdown("""
### Composite Score (0–100)
| Factor | Weight | Description |
|---|---|---|
| **GC Content** | 25 % | Ideal 40–65 %; extremes reduce efficiency |
| **Seed Region** | 30 % | Last 12 bp; most critical for Cas9 specificity |
| **Homopolymer** | 15 % | TTTT terminates Pol-III transcription |
| **Self-Complementarity** | 15 % | Hairpins prevent guide loading into RISC |
| **Positional Weights** | 15 % | Doench Rule Set 2 inspired preferences |

---
### Off-Target Risk (0–100)
| Factor | Weight | Description |
|---|---|---|
| **Seed Region Risk** | 50 % | AT-rich seeds → non-specific binding |
| **Repetitive Elements** | 30 % | Low-complexity / dinucleotide repeat detection |
| **Regulatory Motifs** | 20 % | TATA-box, splice sites, poly-A signal homology |

---
### PAM Systems
| Cas Protein | PAM | Guide | Notes |
|---|---|---|---|
| **SpCas9** | NGG (3′) | 20 bp | Widest use; high efficiency |
| **SaCas9** | NNGRRT (3′) | 21 bp | Smaller size; ideal for AAV |
| **Cas12a (Cpf1)** | TTTV (5′) | 23 bp | Staggered cut; CRISPRa |

---
### Validation Primer Design
Primers designed with **Wallace rule Tm** (2·AT + 4·GC).  
Criteria: Length 18–24 bp · Tm 55–65 °C · GC 40–60 % · No 3′ TTT/GGG.  
Amplicons of **350–900 bp** are optimal for T7E1 and TIDE/ICE assays.

---
### References
- Doench JG et al. (2016) *Nat Biotechnol* — Optimized sgRNA design  
- Hsu PD et al. (2013) *Nat Biotechnol* — DNA targeting specificity of Cas9  
- Ran FA et al. (2013) *Nat Protoc* — CRISPR-Cas9 genome engineering  
- Kim HK et al. (2019) *Nat Biotechnol* — DeepSpCas9 activity prediction  
    """)