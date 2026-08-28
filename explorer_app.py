from __future__ import annotations

from pathlib import Path

import pandas as pd
import polars as pl
import streamlit as st


ROOT = Path(__file__).resolve().parent
VARIANTS = ROOT / "outputs" / "all_variants.parquet"
CANDIDATES = ROOT / "outputs" / "mva_suspected_variants.csv"

st.set_page_config(page_title="MVA Variant Atlas", page_icon="◈", layout="wide")
st.markdown(
    """
    <style>
    :root { --ink:#14231f; --paper:#f5f2e9; --sage:#dce8df; --rust:#b94f35; --gold:#d6a84b; }
    .stApp { background: radial-gradient(circle at 85% 3%, #dce8df 0, transparent 28%), var(--paper); color:var(--ink); }
    [data-testid="stHeader"] { background: transparent; }
    .hero { border-top: 8px solid var(--ink); border-bottom:1px solid #a9b8af; padding:1.6rem 0 1.1rem; margin-bottom:1rem; }
    .eyebrow { color:#8d3d2a; font-size:.74rem; font-weight:800; letter-spacing:.17em; text-transform:uppercase; }
    .hero h1 { font-family:Georgia,serif; font-size:3rem; line-height:1; margin:.35rem 0 .6rem; color:var(--ink); }
    .hero p { max-width:850px; font-size:1.02rem; color:#43534d; }
    .callout { background:#fffaf0; border-left:5px solid var(--rust); padding:1rem 1.15rem; margin:.5rem 0 1rem; }
    .evidence { background:#e9f0eb; border:1px solid #b8c8be; padding:1rem 1.15rem; border-radius:3px; }
    [data-testid="stMetric"] { background:#fffdf8; border:1px solid #ccd5ce; padding:.65rem .85rem; }
    [data-testid="stSidebar"] { background:#172923; }
    [data-testid="stSidebar"] * { color:#f4efe2; }
    [data-testid="stSidebar"] input { color:#14231f; }
    div[data-baseweb="tab-list"] { gap:1.5rem; border-bottom:1px solid #9caf9f; }
    button[data-baseweb="tab"] { font-weight:700; }
    </style>
    """,
    unsafe_allow_html=True,
)


@st.cache_data(show_spinner=False)
def load_candidates() -> pd.DataFrame:
    return pd.read_csv(CANDIDATES, encoding="utf-8-sig").fillna("")


@st.cache_data(show_spinner=False)
def dataset_record_count() -> int:
    return int(pl.scan_parquet(VARIANTS).select(pl.len()).collect(engine="streaming").item())


def filtered_scan(
    chroms: tuple[str, ...], genotypes: tuple[str, ...], variant_types: tuple[str, ...],
    filters: tuple[str, ...], min_depth: int, min_gq: int, only_mva: bool, search: str,
) -> pl.LazyFrame:
    query = pl.scan_parquet(VARIANTS)
    if chroms:
        query = query.filter(pl.col("chrom").is_in(chroms))
    if genotypes:
        query = query.filter(pl.col("genotype").is_in(genotypes))
    if variant_types:
        query = query.filter(pl.col("variant_type").is_in(variant_types))
    if filters:
        query = query.filter(pl.col("filter").is_in(filters))
    if min_depth:
        query = query.filter(pl.col("depth").fill_null(0) >= min_depth)
    if min_gq:
        query = query.filter(pl.col("genotype_quality").fill_null(0) >= min_gq)
    if only_mva:
        query = query.filter(pl.col("mva_gene") != "")
    if search.strip():
        term = search.strip()
        if ":" in term:
            parts = term.replace(",", "").split(":", 1)
            if len(parts) == 2 and parts[1].isdigit():
                query = query.filter((pl.col("chrom") == parts[0].removeprefix("chr")) & (pl.col("pos") == int(parts[1])))
            else:
                query = query.filter(pl.col("variant_key").str.contains(term, literal=True) | pl.col("id").str.contains(term, literal=True))
        else:
            query = query.filter(pl.col("variant_key").str.contains(term, literal=True) | pl.col("id").str.contains(term, literal=True))
    return query


@st.cache_data(show_spinner="Querying local variants…")
def query_variants(
    chroms: tuple[str, ...], genotypes: tuple[str, ...], variant_types: tuple[str, ...],
    filters: tuple[str, ...], min_depth: int, min_gq: int, only_mva: bool, search: str,
    page: int, page_size: int,
) -> tuple[int, pd.DataFrame]:
    query = filtered_scan(chroms, genotypes, variant_types, filters, min_depth, min_gq, only_mva, search)
    total = query.select(pl.len()).collect(engine="streaming").item()
    columns = [
        "variant_key", "chrom", "pos", "id", "ref", "alt", "variant_type", "filter", "qual",
        "genotype", "depth", "genotype_quality", "allelic_depth_ref", "allelic_depth_alt_total",
        "alt_allele_balance", "mapping_quality", "quality_by_depth", "fisher_strand", "mva_gene",
    ]
    frame = query.select(columns).slice((page - 1) * page_size, page_size).collect(engine="streaming")
    return int(total), frame.to_pandas()


if not VARIANTS.exists() or not CANDIDATES.exists():
    st.error("Explorer datasets are missing. Run the pipeline preparation steps first.")
    st.stop()

candidates = load_candidates()
record_count = dataset_record_count()
top_gene = str(candidates.iloc[0]["gene"]) if not candidates.empty else "None"
st.markdown(
    """
    <section class="hero">
      <div class="eyebrow">Rare disease genomic workbench · GRCh38</div>
      <h1>MVA Variant Atlas</h1>
      <p>A private, local explorer for the proband VCF, with a focused evidence trail for Mosaic Variegated Aneuploidy.</p>
    </section>
    """,
    unsafe_allow_html=True,
)

metric1, metric2, metric3, metric4 = st.columns(4)
metric1.metric("VCF records", f"{record_count:,}")
metric2.metric("MVA coding candidates", f"{len(candidates):,}")
metric3.metric("Top gene", top_gene)
metric4.metric("Reference", "GRCh38")

tab_candidates, tab_all, tab_evidence = st.tabs(["Priority candidates", "All variants", "Evidence & limits"])

with tab_candidates:
    if not candidates.empty:
        leading = candidates.iloc[0]
        st.markdown(
            f'<div class="callout"><strong>Leading local candidate:</strong> '
            f'{leading["gene"]} · {leading["variant_key_grch38"]}. '
            'This is research prioritization; phase, segregation, and clinical classification remain unresolved.</div>',
            unsafe_allow_html=True,
        )
    display_columns = [
        "priority_tier", "gene", "variant_key_grch38", "genotype", "depth", "alt_allele_balance",
        "worst_consequence", "preferred_transcript_hgvs_c", "preferred_transcript_hgvs_p",
        "clinvar_significance", "interpretation_summary",
    ]
    st.dataframe(
        candidates[display_columns], hide_index=True, width="stretch",
        column_config={
            "priority_tier": "Priority", "variant_key_grch38": "GRCh38 variant", "alt_allele_balance": st.column_config.NumberColumn("Alt balance", format="%.3f"),
            "preferred_transcript_hgvs_c": "Coding HGVS", "preferred_transcript_hgvs_p": "Protein HGVS",
            "interpretation_summary": st.column_config.TextColumn("Interpretation", width="large"),
        },
    )
    labels = [f"{r.gene} · {r.variant_key_grch38} · {r.priority_tier}" for r in candidates.itertuples()]
    selected_label = st.selectbox("Inspect candidate evidence", labels)
    selected = candidates.iloc[labels.index(selected_label)]
    left, right = st.columns([1, 1])
    with left:
        st.subheader(f"{selected['gene']}  {selected['preferred_transcript_hgvs_p'] or selected['hgvs_p']}")
        st.write(selected["interpretation_summary"])
        st.code(selected["variant_key_grch38"], language=None)
        st.write(f"Genotype **{selected['genotype']}** · DP **{selected['depth']}** · GQ **{selected['genotype_quality']}** · alt balance **{selected['alt_allele_balance']}**")
    with right:
        st.markdown('<div class="evidence">', unsafe_allow_html=True)
        st.write(f"**ClinVar:** {selected['clinvar_significance'] or 'No local assertion'}")
        st.write(f"**Review status:** {selected['clinvar_review_status'] or 'Not available'}")
        st.write(f"**Condition:** {selected['clinvar_condition'] or 'Not available'}")
        st.link_button("Open supporting record", selected["evidence_url"])
        st.markdown("</div>", unsafe_allow_html=True)
    st.download_button(
        "Download candidate CSV", CANDIDATES.read_bytes(), file_name="mva_suspected_variants.csv", mime="text/csv",
    )

with tab_all:
    st.caption("Filters query the local Parquet dataset. Empty selections mean ‘all’. Site AF is the single-sample VCF allele frequency—not a population frequency.")
    with st.form("variant_filters"):
        row1 = st.columns(4)
        chroms = row1[0].multiselect("Chromosome", [str(x) for x in range(1, 23)] + ["X", "Y", "M"])
        genotypes = row1[1].multiselect("Genotype", ["0/1", "1/1", "0|1", "1|0", "1|1", "./."])
        types = row1[2].multiselect("Variant type", ["SNV", "indel/complex", "SV/symbolic"])
        call_filters = row1[3].multiselect("Call filter", ["PASS", "LowQual", "FS60", "MQ40", "QD2", "MQRankSum-12.5", "RPRS-8"])
        row2 = st.columns([1, 1, 1, 2])
        min_depth = row2[0].number_input("Minimum DP", min_value=0, max_value=500, value=0)
        min_gq = row2[1].number_input("Minimum GQ", min_value=0, max_value=999, value=0)
        only_mva = row2[2].checkbox("Only MVA loci")
        search = row2[3].text_input("Variant search", placeholder="rsID, 1:123456, or exact variant key")
        submitted = st.form_submit_button("Apply filters", width="stretch")
    page_size = st.select_slider("Rows per page", [25, 50, 100, 250], value=50)
    page = st.number_input("Page", min_value=1, value=1, step=1)
    total, result = query_variants(
        tuple(chroms), tuple(genotypes), tuple(types), tuple(call_filters), int(min_depth), int(min_gq),
        bool(only_mva), search, int(page), int(page_size),
    )
    st.write(f"**{total:,} matching records** · showing page {int(page):,}")
    st.dataframe(
        result, hide_index=True, width="stretch", height=560,
        column_config={"alt_allele_balance": st.column_config.NumberColumn("Alt balance", format="%.3f"), "qual": st.column_config.NumberColumn("QUAL", format="%.2f")},
    )

with tab_evidence:
    st.subheader("What this analysis supports")
    st.markdown(
        """
        - The input VCF is checked for readability, reference assembly compatibility, and indexability.
        - Target loci are normalized and annotated locally against a configured GRCh38 transcript database and ClinVar release.
        - Candidates are ranked transparently using inheritance fit, consequence, call quality, population frequency, and curated assertions.
        - Patient-level findings are loaded from local, Git-ignored outputs and are not stored in this repository.
        """
    )
    st.subheader("What remains unresolved")
    st.markdown(
        """
        - Recessive candidate pairs require evidence that alleles are in trans.
        - Population frequency and in-silico evidence depend on the locally configured annotation resources.
        - This small-variant VCF does not establish mosaic whole-chromosome aneuploidy and is not a substitute for karyotype/CMA/FISH.
        - CNVs, structural variants, poorly covered exons, and regulatory variants require FASTQ/BAM/CRAM-aware analysis.
        - The output is research prioritization and must not be used as a clinical diagnosis without accredited review and orthogonal confirmation.
        """
    )
    st.subheader("Highest-ranked local candidates")
    st.dataframe(
        candidates[["priority_tier", "gene", "variant_key_grch38", "worst_consequence", "clinvar_significance"]].head(5),
        hide_index=True,
        width="stretch",
    )
