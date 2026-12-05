"""GeneLens: enter DNA variants, detect the gene and the defect, see it on images.

Run locally:   streamlit run app.py
Educational / research demo on synthetic data. Not a diagnostic tool.
"""
import math
import os

import pandas as pd
import streamlit as st

import streamlit.components.v1 as components

import genelens_core as gl
from helix import helix_zoom_html

st.set_page_config(page_title="GeneLens", page_icon="🧬", layout="wide")


def secret(name: str) -> str:
    """Read a key from Streamlit secrets (Streamlit Cloud / Hugging Face) or environment variables."""
    try:
        if name in st.secrets:
            return str(st.secrets[name])
    except Exception:
        pass
    return os.getenv(name, "")


# ------------------------------------------------------------------ design tokens
INK = "#0E2A33"        # deep blue-green: text, primary button
BENCH = "#F4F7F6"      # cool lab-bench white: page background
PAPER = "#FFFFFF"      # input surfaces
RULE = "#D5DEDC"       # borders
MUTED = "#5B6F74"      # secondary text
BASE = {"A": "#1F9D55", "C": "#2563C9", "G": "#3B3B3B", "T": "#D23C3C"}   # Sanger trace colours

st.markdown(f"""
<style>
@import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans:wght@400;500;600;700&display=swap');

html, body, [class*="css"], .stApp, .stMarkdown, button, input, textarea, select {{
  font-family: 'IBM Plex Sans', system-ui, sans-serif;
}}
.stApp {{ background: {BENCH}; color: {INK}; }}
#MainMenu, footer, header[data-testid="stHeader"] {{ visibility: hidden; height: 0; }}
.block-container {{ max-width: 1180px; padding-top: 2.2rem; padding-bottom: 3rem; }}

/* hero */
h1.gl-title {{ font-size: 3.6rem !important; padding: 0 0 .5rem !important; font-weight: 700; letter-spacing: -0.03em; line-height: 1; margin: 0; color: {INK}; }}
.gl-lede {{ font-size: 1.15rem; line-height: 1.55; color: {MUTED}; max-width: 60ch; margin: .9rem 0 0; }}
.gl-trace {{ margin: 1.6rem 0 .3rem; background: {PAPER}; border: 1px solid {RULE}; border-radius: 14px;
             padding: 18px 22px 10px; }}
.gl-trace svg {{ width: 100%; height: auto; display: block; }}
.gl-trace .wave {{ fill: none; stroke-width: 2.2; stroke-linejoin: round;
                   stroke-dasharray: 2400; stroke-dashoffset: 2400; animation: draw 2.2s ease-out forwards; }}
@keyframes draw {{ to {{ stroke-dashoffset: 0; }} }}
@media (prefers-reduced-motion: reduce) {{ .gl-trace .wave {{ animation: none; stroke-dashoffset: 0; }} }}
.gl-caption {{ font-size: .92rem; color: {MUTED}; margin: .2rem 0 2rem; }}
.gl-caption code, .gl-mono {{ font-family: 'IBM Plex Mono', monospace; font-size: .9em; color: {INK};
                              background: transparent; padding: 0; }}

/* section headings */
h2.gl-h2 {{ font-size: 1.3rem !important; font-weight: 600 !important; padding: 0 !important; letter-spacing: -0.01em; margin: 0 0 .35rem; color: {INK}; }}
.gl-sub {{ color: {MUTED}; font-size: .98rem; margin: 0 0 1rem; }}

/* format list */
.gl-formats {{ border-left: 3px solid {RULE}; padding: .2rem 0 .2rem 1rem; margin-bottom: 1.2rem; }}
.gl-formats p {{ margin: .45rem 0; color: {MUTED}; font-size: .95rem; }}
.gl-formats span {{ font-family: 'IBM Plex Mono', monospace; color: {INK}; font-size: .9rem; }}

/* inputs */
textarea {{ font-family: 'IBM Plex Mono', monospace !important; font-size: .95rem !important; }}
textarea, .stTextInput input {{ background: {PAPER} !important; border-radius: 10px !important; }}
[data-testid="stFileUploaderDropzone"] {{ background: {PAPER}; border-radius: 10px; }}

/* primary action */
.stButton > button[kind="primary"] {{
  background: {INK}; border: 1px solid {INK}; color: #fff; border-radius: 10px;
  font-weight: 600; font-size: 1.05rem; padding: .75rem 0; letter-spacing: .01em;
}}
.stButton > button[kind="primary"] p {{ font-size: 1.05rem; font-weight: 600; }}
.stButton > button[kind="primary"]:hover {{ background: #163C48; border-color: #163C48; color: #fff; }}
.stButton > button:focus-visible {{ outline: 3px solid {BASE['C']}; outline-offset: 2px; }}

/* verdict tally */
.gl-tally {{ display: flex; flex-wrap: wrap; gap: .6rem 1.6rem; margin: 1.6rem 0 1rem; align-items: baseline; }}
.gl-tally div {{ display: flex; align-items: baseline; gap: .45rem; font-size: 1rem; color: {MUTED}; }}
.gl-tally b {{ font-size: 1.9rem; font-weight: 700; color: {INK}; }}
.gl-dot {{ width: .7rem; height: .7rem; border-radius: 50%; display: inline-block; transform: translateY(-.15rem); }}

/* drug notes */
.gl-note {{ border-left: 4px solid {gl.CATEGORY_COLOURS['Drug response']}; background: {PAPER};
            padding: .8rem 1rem; border-radius: 0 10px 10px 0; margin: .6rem 0; }}
.gl-note h4 {{ margin: 0 0 .25rem; font-size: 1rem; color: {INK}; }}
.gl-note p {{ margin: 0; color: {MUTED}; font-size: .95rem; line-height: 1.5; }}

/* tabs */
.stTabs [data-baseweb="tab-list"] {{ gap: 1.6rem; border-bottom: 1px solid {RULE}; }}
.stTabs [data-baseweb="tab"] {{ font-weight: 500; padding: .6rem 0; }}
.stTabs [aria-selected="true"] {{ color: {INK}; }}
.gl-foot {{ color: {MUTED}; font-size: .88rem; line-height: 1.6; max-width: 80ch; margin-top: 3rem;
            border-top: 1px solid {RULE}; padding-top: 1.2rem; }}
</style>
""", unsafe_allow_html=True)


# ------------------------------------------------------------------ hero
st.markdown('<h1 class="gl-title">GeneLens</h1>', unsafe_allow_html=True)
st.markdown('<p class="gl-lede">Paste DNA variants and see which gene they hit, what the change does to the protein, '
            'and whether it is known to cause disease or change how a drug works.</p>', unsafe_allow_html=True)
def embed(page: str, height: int):
    """st.iframe on current Streamlit; components.html on older versions."""
    if hasattr(st, "iframe"):
        st.iframe(page, height=height)
    else:
        components.html(page, height=height)


hero = st.container()   # filled at the end: example variant, or the user's chosen variant after Detect


def show_variant_in_hero(f):
    """Always draw the user's variant. If the surrounding DNA can't be fetched, draw it without the flanks."""
    lft, rgt, note = "", "", ""
    if not hasattr(gl, "sequence_context"):
        note = "genelens_core.py on GitHub is an older version, so the surrounding DNA is not shown. Upload the latest file."
    else:
        try:
            lft, rgt = gl.sequence_context(f)
        except Exception as e:
            note = f"The DNA around this variant could not be fetched from Ensembl ({e})."
        if not lft and not rgt and not note:
            note = "Ensembl returned no surrounding sequence for this position."
    aa = f.hgvsp.split(":p.")[-1] if f.hgvsp and ":p." in f.hgvsp else None
    codons = getattr(f, "codons", None)
    cod = codons.replace("/", " → ").upper() if codons else None
    st.markdown(f'<p class="gl-caption" style="margin:.4rem 0 .2rem">Showing your variant: <code>{f.gene or "?"} {f.rsid or ""}</code>. '
                f'Change it with the dropdown under the results.</p>', unsafe_allow_html=True)
    embed(helix_zoom_html(
        lft, f.ref, f.alt, rgt, gene=f.gene or "Unknown gene",
        where=f"Chromosome {f.chrom}, position {int(f.pos):,} (+ strand)",
        codon_change=cod, aa_change=aa, verdict=f.category,
        verdict_colour=gl.CATEGORY_COLOURS[f.category]), height=575)
    if note:
        st.caption(note)
    return True


def fill_hero():
  with hero:
      opts = st.session_state.get("zoom_options") if st.session_state.get("findings") else None
      shown = False
      if opts:
          idx = st.session_state.get("zoom_idx", 0) or 0
          with st.spinner("Reading the DNA around your variant"):
              shown = show_variant_in_hero(opts[min(idx, len(opts) - 1)])
      if not shown:
          st.write("")
          embed(helix_zoom_html(
              "CTGACTCCTG", "A", "T", "GGAGAAGTCT",
              gene="HBB, the beta-globin gene (example)", where="Chromosome 11, coding position c.20",
              codon_change="GAG → GTG", aa_change="Glu7Val", verdict="Pathogenic: sickle cell disease",
              verdict_colour=gl.CATEGORY_COLOURS["Pathogenic"]), height=575)
          st.markdown('<p class="gl-caption">This is an example: one changed letter in <code>HBB</code> swaps glutamate '
                      'for valine and causes sickle cell disease. Enter your own variants below and select Detect '
                      'variants to see them here. Educational demo, not a medical diagnosis.</p>', unsafe_allow_html=True)


# ------------------------------------------------------------------ input
EXAMPLES = {
    "Sickle cell": "rs334",
    "By position": "11:5227002 T>A",
    "BRCA1 + chemo risk": "rs80357906, rs3918290, rs1142345",
    "Statins + warfarin": "rs5742904\nrs4149056\nrs1799853\nrs9923231",
    "VCF lines": "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO\n"
                 "11\t5227002\trs334\tT\tA\t.\tPASS\t.\tGT\t1/1\n"
                 "10\t94781859\trs4244285\tG\tA\t.\tPASS\t.\tGT\t0/1",
}

left, right = st.columns([3, 2], gap="large")
with left:
    st.markdown('<h2 class="gl-h2">Your variants</h2>', unsafe_allow_html=True)
    st.markdown('<p class="gl-sub">Type or paste one per line, or start from an example.</p>', unsafe_allow_html=True)
    pick = st.pills("Examples", list(EXAMPLES), label_visibility="collapsed")
    text = st.text_area("Variants", value=EXAMPLES.get(pick, ""), height=170, label_visibility="collapsed",
                        placeholder="rs334\n11:5227002 T>A\nchr10 94781859 G A")
    with st.expander("Upload a VCF or CSV file instead"):
        upload = st.file_uploader("File", type=["vcf", "csv", "txt"], label_visibility="collapsed")
    if upload is not None:
        text = upload.getvalue().decode("utf-8", errors="ignore")

with right:
    st.markdown('<h2 class="gl-h2">What you can paste</h2>', unsafe_allow_html=True)
    st.markdown(
        '<div class="gl-formats">'
        '<p>A dbSNP ID such as <span>rs334</span></p>'
        '<p>A position and change, <span>11:5227002 T&gt;A</span></p>'
        '<p>Lines from a VCF file; the genotype column is read if present</p>'
        '<p>A CSV exported from the BigQuery <span>patient_variants</span> table</p>'
        '</div>', unsafe_allow_html=True)
    title = st.text_input("Report title", "GeneLens report")
    api_key = secret("GEMINI_API_KEY")
    use_ai = st.toggle("Explain the results in plain language (Gemini)", value=bool(api_key), disabled=not api_key,
                       help="Gemini only sees the facts GeneLens retrieved. Needs a GEMINI_API_KEY secret.")

run = st.button("Detect variants", type="primary", width="stretch")

# ------------------------------------------------------------------ analysis
if run:
    if not text.strip():
        st.info("Add at least one variant above, or pick an example.")
        fill_hero(); st.stop()
    with st.spinner("Looking up each variant in Ensembl, ClinVar and gnomAD"):
        try:
            findings, problems = gl.analyse(text)
        except Exception as e:
            st.error(f"The lookup service did not respond ({e}). Wait a few seconds and select Detect variants again.")
            fill_hero(); st.stop()
    st.session_state["findings"] = findings
    st.session_state["problems"] = problems

findings = st.session_state.get("findings")
if findings is not None:
    problems = st.session_state.get("problems", [])
    if problems:
        st.warning("These lines were not recognised as variants: " + "; ".join(problems[:5]))
    found = [f for f in findings if f.found]
    missing = [f for f in findings if not f.found]
    if missing:
        st.warning("No match in Ensembl for " + ", ".join(f.query for f in missing) + ". Check the ID or position.")
    if not found:
        fill_hero(); st.stop()

    counts = pd.Series([f.category for f in found]).value_counts()
    tally = "".join(
        f'<div><span class="gl-dot" style="background:{col}"></span><b>{int(counts.get(cat, 0))}</b>{cat.lower()}</div>'
        for cat, col in gl.CATEGORY_COLOURS.items() if counts.get(cat, 0))
    st.markdown(f'<div class="gl-tally">{tally}</div>', unsafe_allow_html=True)

    st.session_state["zoom_options"] = found
    st.selectbox("Show in the DNA view at the top", range(len(found)), key="zoom_idx",
                 format_func=lambda i: f"{found[i].gene or '?'}  {found[i].rsid or ''}  {found[i].chrom}:{found[i].pos}  ({found[i].category.lower()})")
    st.caption("The helix at the top of the page now shows this variant. Scroll up to see it.")

    tab1, tab2, tab3, tab4 = st.tabs(["Report card", "Genome map", "Protein view", "All details"])

    with tab1:
        card = gl.report_card(found, title)
        st.image(card, width="stretch")
        st.download_button("Download report card", card, "genelens_report.png", "image/png")
        if use_ai and api_key:
            with st.spinner("Writing the plain-language explanation"):
                try:
                    st.markdown(gl.explain_with_gemini(found, api_key, secret("GEMINI_MODEL") or "gemini-2.5-flash"))
                except Exception as e:
                    st.info(f"The explanation could not be generated ({e}). The report card above is complete.")
        for f in found:
            if f.pgx_note:
                st.markdown(f'<div class="gl-note"><h4>{f.gene}, {f.pgx_name}</h4><p>{f.pgx_note} '
                            f'Summarised from CPIC guidelines.</p></div>', unsafe_allow_html=True)

    with tab2:
        img = gl.chromosome_map(found)
        st.image(img, width="stretch")
        st.download_button("Download genome map", img, "genelens_genome_map.png", "image/png")

    with tab3:
        coding = [f for f in found if f.protein_pos and f.protein_id]
        if not coding:
            st.info("None of these variants changes a protein position. They sit in promoters or between exons.")
        else:
            sel = st.selectbox("Variant", coding, format_func=lambda f: f"{f.gene} {f.hgvsp.split(':')[-1] if f.hgvsp else f.rsid}")
            with st.spinner("Fetching the protein and its domains"):
                length, domains = gl.protein_info(sel.protein_id)
            png = gl.lollipop(sel, length, domains)
            if png:
                st.image(png, width="stretch")
                st.download_button("Download protein view", png, f"genelens_{sel.gene}_protein.png", "image/png")
            st.caption(f"Protein {sel.protein_id}. Domains from Pfam via Ensembl. "
                       f"SIFT: {sel.sift or 'not available'}. PolyPhen: {sel.polyphen or 'not available'}.")

    with tab4:
        df = pd.DataFrame([{
            "sample": f.sample, "gene": f.gene, "rsid": f.rsid, "location": f"{f.chrom}:{f.pos}",
            "change": f"{f.ref}>{f.alt}", "genotype": f.genotype, "consequence": f.consequence,
            "impact": f.impact, "protein change": f.hgvsp, "ClinVar": ", ".join(f.clinvar),
            "gnomAD frequency": f.gnomad_af, "verdict": f.category,
            "conditions": "; ".join(f.phenotypes),
        } for f in found])
        st.dataframe(df, width="stretch", hide_index=True)
        st.download_button("Download table as CSV", df.to_csv(index=False), "genelens_findings.csv", "text/csv")

fill_hero()

st.markdown(
    '<p class="gl-foot">Variant effects, ClinVar significance and gnomAD frequencies come from the Ensembl VEP API '
    '(GRCh38). Protein domains come from Pfam through Ensembl. Drug notes are short summaries of CPIC guidelines. '
    'Plain-language explanations are written by Gemini using only the facts shown here. '
    'Built by Anjali Bhushan.</p>', unsafe_allow_html=True)
