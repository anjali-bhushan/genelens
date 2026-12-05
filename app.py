"""GeneLens - enter DNA variants, detect the gene and the defect, see it on images.

Run locally:   streamlit run app.py
Educational / research demo on synthetic data. Not a diagnostic tool.
"""
import os
import pandas as pd
import streamlit as st

import genelens_core as gl

st.set_page_config(page_title="GeneLens", page_icon="🧬", layout="wide")


def secret(name: str) -> str:
    """Read a key from Streamlit secrets (Hugging Face / Streamlit Cloud) or environment variables."""
    try:
        if name in st.secrets:
            return str(st.secrets[name])
    except Exception:
        pass
    return os.getenv(name, "")

EXAMPLES = {
    "Single variant (rsID)": "rs334",
    "Position + change": "11:5227002 T>A",
    "Synthetic patient GL-P002 (rsIDs)": "rs80357906, rs3918290, rs1142345",
    "Synthetic patient GL-P003 (rsIDs)": "rs5742904\nrs4149056\nrs1799853\nrs9923231",
    "VCF lines": "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO\n"
                 "11\t5227002\trs334\tT\tA\t.\tPASS\t.\tGT\t1/1\n"
                 "10\t94781859\trs4244285\tG\tA\t.\tPASS\t.\tGT\t0/1",
}

# ---------------- header ----------------
st.title("🧬 GeneLens")
st.caption("Enter DNA variants → GeneLens finds the gene, what the change does, whether it is known to "
           "cause disease or affect drug response, and shows it on the genome and the protein.")
st.warning("Educational demo on synthetic / public reference data. **Not a medical diagnosis.**", icon="⚠️")

# ---------------- input ----------------
left, right = st.columns([3, 2])
with left:
    ex = st.selectbox("Load an example (optional)", ["—"] + list(EXAMPLES))
    default = EXAMPLES.get(ex, "")
    text = st.text_area(
        "Enter variants — one per line",
        value=default, height=170,
        placeholder="rs334\n11:5227002 T>A\nchr10 94781859 G A\n…or paste VCF lines / a BigQuery CSV export",
    )
    upload = st.file_uploader("…or upload a .vcf / .csv file", type=["vcf", "csv", "txt"])
    if upload is not None:
        text = upload.getvalue().decode("utf-8", errors="ignore")
with right:
    st.markdown("**Accepted formats**")
    st.markdown(
        "- rsID: `rs334` (comma-separated is fine)\n"
        "- position + change: `11:5227002 T>A` or `chr11 5227002 T A`\n"
        "- VCF data lines (tab-separated; GT column read if present)\n"
        "- CSV exported from the BigQuery `patient_variants` table"
    )
    title = st.text_input("Report title", "GeneLens report")
    api_key = secret("GEMINI_API_KEY")
    use_ai = st.toggle("Add Gemini plain-language explanation", value=bool(api_key), disabled=not api_key,
                       help="Needs a GEMINI_API_KEY secret. The model only sees the retrieved facts.")

run = st.button("🔍 Detect", type="primary", width="stretch")

# ---------------- analysis ----------------
if run:
    if not text.strip():
        st.info("Enter at least one variant.")
        st.stop()
    with st.spinner("Looking up variants in Ensembl VEP (ClinVar, gnomAD)…"):
        try:
            findings, problems = gl.analyse(text)
        except Exception as e:  # network / API errors
            st.error(f"Lookup failed: {e}")
            st.stop()
    st.session_state["findings"] = findings
    st.session_state["problems"] = problems

findings = st.session_state.get("findings")
if findings is not None:
    problems = st.session_state.get("problems", [])
    if problems:
        st.warning("Could not read these lines: " + "; ".join(problems[:5]))
    found = [f for f in findings if f.found]
    missing = [f for f in findings if not f.found]
    if missing:
        st.warning("Not found in Ensembl: " + ", ".join(f.query for f in missing))
    if not found:
        st.stop()

    # summary metrics
    cats = pd.Series([f.category for f in found]).value_counts()
    cols = st.columns(len(gl.CATEGORY_COLOURS))
    for c, cat in zip(cols, gl.CATEGORY_COLOURS):
        c.metric(cat, int(cats.get(cat, 0)))

    tab1, tab2, tab3, tab4 = st.tabs(["📋 Report card", "🗺️ Genome map", "🧪 Protein view", "📄 Details"])

    with tab1:
        card = gl.report_card(found, title)
        st.image(card, width="stretch")
        st.download_button("Download report card (PNG)", card, "genelens_report.png", "image/png")
        if use_ai and api_key:
            with st.spinner("Gemini is writing the explanation (grounded in the facts above)…"):
                try:
                    model = secret("GEMINI_MODEL") or "gemini-2.5-flash"
                    st.markdown(gl.explain_with_gemini(found, api_key, model))
                except Exception as e:
                    st.info(f"Explanation unavailable ({e}). The report above is complete without it.")
        for f in found:
            if f.pgx_note:
                st.info(f"**{f.gene} · {f.pgx_name}** — {f.pgx_note}  \n*Source: summarised from CPIC guidelines.*")

    with tab2:
        img = gl.chromosome_map(found)
        st.image(img, width="stretch")
        st.download_button("Download genome map (PNG)", img, "genelens_genome_map.png", "image/png")

    with tab3:
        coding = [f for f in found if f.protein_pos and f.protein_id]
        if not coding:
            st.info("None of these variants change a protein position (e.g. promoter or intronic variants).")
        else:
            pick = st.selectbox("Variant", coding, format_func=lambda f: f"{f.gene} · {f.hgvsp or f.rsid}")
            with st.spinner("Fetching protein length and domains…"):
                length, domains = gl.protein_info(pick.protein_id)
            png = gl.lollipop(pick, length, domains)
            if png:
                st.image(png, width="stretch")
                st.download_button("Download protein view (PNG)", png, f"genelens_{pick.gene}_protein.png", "image/png")
            st.caption(f"Protein {pick.protein_id} · domains from Pfam via Ensembl · SIFT: {pick.sift or 'n/a'} · "
                       f"PolyPhen: {pick.polyphen or 'n/a'}")

    with tab4:
        df = pd.DataFrame([{
            "sample": f.sample, "gene": f.gene, "rsid": f.rsid, "location": f"{f.chrom}:{f.pos}",
            "change": f"{f.ref}>{f.alt}", "genotype": f.genotype, "consequence": f.consequence,
            "impact": f.impact, "protein change": f.hgvsp, "ClinVar": ", ".join(f.clinvar),
            "gnomAD AF": f.gnomad_af, "verdict": f.category,
            "conditions (Ensembl phenotypes)": "; ".join(f.phenotypes),
        } for f in found])
        st.dataframe(df, width="stretch", hide_index=True)
        st.download_button("Download table (CSV)", df.to_csv(index=False), "genelens_findings.csv", "text/csv")

st.divider()
st.caption("Data: Ensembl VEP REST API (GRCh38) incl. ClinVar significance and gnomAD frequencies · "
           "Pfam domains via Ensembl · pharmacogenomic notes summarised from CPIC · explanations by Gemini "
           "restricted to retrieved facts. Built by Anjali Bhushan.")
