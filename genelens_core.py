"""
GeneLens core: parse input -> annotate with Ensembl VEP -> interpret -> draw images.

Data sources (all public, queried live):
  * Ensembl VEP REST API  - genomic position, gene, consequence, protein change,
                            SIFT/PolyPhen, ClinVar significance, gnomAD frequency
  * Ensembl sequence/overlap endpoints - protein length and Pfam domains (lollipop plot)
  * Curated pharmacogenomics table (below) - summarised from CPIC guidelines

Educational / research tool. NOT a diagnostic device.
"""
from __future__ import annotations

import io
import json
import re
import time
from dataclasses import dataclass, field, asdict

import requests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle

ENSEMBL = "https://rest.ensembl.org"
HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}

# GRCh38 chromosome lengths (Genome Reference Consortium)
CHROM_LEN = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555, "5": 181538259,
    "6": 170805979, "7": 159345973, "8": 145138636, "9": 138394717, "10": 133797422,
    "11": 135086622, "12": 133275309, "13": 114364328, "14": 107043718, "15": 101991189,
    "16": 90338345, "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
    "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415,
}
CHROMS = list(CHROM_LEN)

# Colour per interpretation category
CATEGORY_COLOURS = {
    "Pathogenic":     "#d1495b",
    "Drug response":  "#e08a1e",
    "Uncertain":      "#8a5cc7",
    "Benign":         "#2e9e6b",
    "Not in ClinVar": "#9aa0a6",
}

# Curated pharmacogenomics notes (summarised from CPIC guidelines, cpicpgx.org).
# Educational summaries only; prescribing decisions follow the full guideline.
PGX = {
    "rs4244285":  ("CYP2C19*2", "No-function allele. Reduced activation of clopidogrel; CPIC suggests an alternative antiplatelet for poor/intermediate metabolisers (ACS/PCI)."),
    "rs12248560": ("CYP2C19*17", "Increased-function allele. Faster metabolism of some SSRIs and PPIs; may affect dosing."),
    "rs1799853":  ("CYP2C9*2", "Decreased-function allele. Lower warfarin dose requirement; affects some NSAIDs and phenytoin."),
    "rs1057910":  ("CYP2C9*3", "Decreased-function allele. Lower warfarin dose requirement; affects some NSAIDs and phenytoin."),
    "rs9923231":  ("VKORC1 -1639G>A", "Increased warfarin sensitivity; lower starting dose (used with CYP2C9 in CPIC warfarin dosing)."),
    "rs4149056":  ("SLCO1B1*5 (c.521T>C)", "Decreased transporter function. Higher simvastatin exposure and myopathy risk; CPIC suggests lower dose or alternative statin."),
    "rs3918290":  ("DPYD*2A", "No-function allele. High risk of severe toxicity with fluoropyrimidines (5-FU, capecitabine); CPIC suggests dose reduction or avoidance."),
    "rs1142345":  ("TPMT*3C", "No-function allele. Risk of myelosuppression with thiopurines (azathioprine, mercaptopurine); CPIC suggests dose reduction."),
}


# The clinically relevant alternate allele (+ strand, GRCh38) for multi-allelic rsIDs used in the demo.
KNOWN_ALT = {
    "rs334": "A", "rs4244285": "A", "rs12248560": "T", "rs1799853": "T", "rs1057910": "C",
    "rs9923231": "T", "rs4149056": "C", "rs3918290": "T", "rs1142345": "C", "rs28934578": "T",
    "rs5742904": "T", "rs11591147": "T", "rs121908120": "T", "rs1801133": "A",
}
SIG_RANK = ["pathogenic", "likely_pathogenic", "drug_response", "risk_factor", "uncertain_significance"]


# ----------------------------------------------------------------------------------
# 1. Parsing user input
# ----------------------------------------------------------------------------------
@dataclass
class Query:
    raw: str
    kind: str                 # "id" (rsID) or "vcf" (position-based)
    value: str                # rsID, or a VCF-style line "chrom pos id ref alt . . ."
    alt: str | None = None
    genotype: str | None = None
    sample: str | None = None


RS_RE = re.compile(r"^rs\d+$", re.I)
POS_RE = re.compile(r"^(?:chr)?([0-9]{1,2}|X|Y)[:\s]+(\d+)[\s:]+([ACGT]+)\s*(?:>|/|\s)\s*([ACGT]+)$", re.I)


def parse_input(text: str) -> tuple[list[Query], list[str]]:
    """Accepts, one per line (or comma-separated for rsIDs):
       rs334 | 11:5227002 T>A | chr11 5227002 T A | VCF lines | BigQuery CSV export rows."""
    queries, problems = [], []
    lines = [l.strip() for l in text.replace("\r", "").split("\n")]
    header = None
    for line in lines:
        if not line or line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            header = line.lstrip("#").split("\t")
            continue
        # BigQuery CSV export (patient_variants table)
        if line.lower().startswith("patient_id,"):
            header = ["csv"] + line.split(",")
            continue
        if header and header[0] == "csv":
            cols = dict(zip(header[1:], line.split(",")))
            if cols.get("chrom") and cols.get("pos"):
                vcf = f"{cols['chrom']} {cols['pos']} {cols.get('rsid', '.')} {cols['ref']} {cols['alt']} . . ."
                queries.append(Query(line, "vcf", vcf, cols["alt"], cols.get("genotype"), cols.get("patient_id")))
            elif cols.get("rsid"):
                queries.append(Query(line, "id", cols["rsid"], None, cols.get("genotype"), cols.get("patient_id")))
            continue
        # VCF data line
        parts = line.split("\t") if "\t" in line else None
        if parts and len(parts) >= 5 and parts[1].isdigit():
            chrom = parts[0].replace("chr", "")
            gt = None
            if len(parts) >= 10 and parts[8].startswith("GT"):
                gt = parts[9].split(":")[0]
            sample = header[9] if header and len(header) > 9 else None
            for alt in parts[4].split(","):
                vcf = f"{chrom} {parts[1]} {parts[2]} {parts[3]} {alt} . . ."
                queries.append(Query(line, "vcf", vcf, alt, gt, sample))
            continue
        # comma/space separated rsIDs
        tokens = [t for t in re.split(r"[,\s]+", line) if t]
        if tokens and all(RS_RE.match(t) for t in tokens):
            queries += [Query(t, "id", t.lower()) for t in tokens]
            continue
        m = POS_RE.match(line)
        if m:
            chrom, pos, ref, alt = m.groups()
            queries.append(Query(line, "vcf", f"{chrom.upper()} {pos} . {ref.upper()} {alt.upper()} . . .", alt.upper()))
            continue
        problems.append(line)
    return queries, problems


# ----------------------------------------------------------------------------------
# 2. Ensembl VEP annotation
# ----------------------------------------------------------------------------------
FULL_OPTS = {"canonical": 1, "hgvs": 1, "protein": 1, "numbers": 1, "af_gnomadg": 1,
             "af_gnomade": 1, "phenotypes": 1, "mane": 1}
MIN_OPTS = {"canonical": 1, "hgvs": 1, "protein": 1}


def _post(path: str, payload: dict, tries: int = 4):
    for attempt in range(tries):
        r = requests.post(ENSEMBL + path, headers=HEADERS, data=json.dumps(payload), timeout=90)
        if r.status_code == 429:
            time.sleep(float(r.headers.get("Retry-After", 2)))
            continue
        if r.ok:
            return r.json()
        if r.status_code == 400 and attempt == 0:
            # an option may not be supported by this VEP release -> retry with minimal options
            payload = {k: v for k, v in payload.items() if k not in FULL_OPTS} | MIN_OPTS
            continue
        time.sleep(1.5 * (attempt + 1))
    r.raise_for_status()


def _get(path: str):
    for _ in range(3):
        r = requests.get(ENSEMBL + path, headers=HEADERS, timeout=60)
        if r.status_code == 429:
            time.sleep(float(r.headers.get("Retry-After", 2)))
            continue
        if r.ok:
            return r.json()
        return None
    return None


def run_vep(queries: list[Query]) -> list[tuple[Query, dict | None]]:
    """Annotate all queries in at most a few batched calls (VEP accepts up to 200 per call)."""
    out = []
    order = {id(q): i for i, q in enumerate(queries)}
    ids = [q for q in queries if q.kind == "id"]
    pos = [q for q in queries if q.kind == "vcf"]
    for i in range(0, len(ids), 200):
        chunk = ids[i:i + 200]
        res = _post("/vep/human/id", {"ids": [q.value for q in chunk]} | FULL_OPTS) or []
        by_id = {}
        for rec in res:
            if rec.get("seq_region_name") in CHROM_LEN:
                by_id.setdefault(rec.get("id", "").lower(), rec)
        out += [(q, by_id.get(q.value.lower())) for q in chunk]
    for i in range(0, len(pos), 200):
        chunk = pos[i:i + 200]
        res = _post("/vep/human/region", {"variants": [q.value for q in chunk]} | FULL_OPTS) or []
        by_input = {rec.get("input", ""): rec for rec in res}
        out += [(q, by_input.get(q.value)) for q in chunk]
    return sorted(out, key=lambda pair: order[id(pair[0])])


# ----------------------------------------------------------------------------------
# 3. Interpretation
# ----------------------------------------------------------------------------------
@dataclass
class Finding:
    query: str
    sample: str | None
    genotype: str | None
    found: bool
    rsid: str | None = None
    chrom: str | None = None
    pos: int | None = None
    ref: str | None = None
    alt: str | None = None
    gene: str | None = None
    transcript: str | None = None
    protein_id: str | None = None
    consequence: str | None = None
    impact: str | None = None
    hgvsc: str | None = None
    hgvsp: str | None = None
    protein_pos: int | None = None
    amino_acids: str | None = None
    codons: str | None = None
    sift: str | None = None
    polyphen: str | None = None
    clinvar: list[str] = field(default_factory=list)
    gnomad_af: float | None = None
    phenotypes: list[str] = field(default_factory=list)
    pgx_name: str | None = None
    pgx_note: str | None = None
    category: str = "Not in ClinVar"

    def as_dict(self):
        return asdict(self)


def _pick_transcript(rec: dict, alt: str | None = None) -> dict:
    tcs = rec.get("transcript_consequences") or []
    if alt:
        same = [t for t in tcs if t.get("variant_allele") == alt]
        tcs = same or tcs
    for key in ("mane_select", "canonical"):
        hit = [t for t in tcs if t.get(key)]
        if hit:
            # prefer protein-coding canonical with a protein position
            hit.sort(key=lambda t: (t.get("protein_start") is None,))
            return hit[0]
    return tcs[0] if tcs else {}


def _clinvar_for_allele(rec: dict, alt: str | None) -> list[str]:
    """ClinVar labels for this variant.

    Prefer labels tied to the exact changed allele. Insertions/deletions are written differently
    in ClinVar's allele field, so if nothing matches exactly, fall back to the labels of the
    colocated variant that shares this rsID (or of the only colocated variant with labels).
    """
    exact, by_id, anyv = [], [], []
    rsid = str(rec.get("id", "")).lower()
    for cv in rec.get("colocated_variants") or []:
        sigs_here = list(cv.get("clin_sig") or [])
        allele_map = cv.get("clin_sig_allele") or ""
        for part in allele_map.split(";"):
            if ":" in part:
                a, sig = part.split(":", 1)
                sigs_here.append(sig)
                if alt and a == alt:
                    exact.append(sig)
        if sigs_here:
            anyv.append(sigs_here)
            if str(cv.get("id", "")).lower() == rsid or str(cv.get("id", "")).startswith("rs"):
                by_id += sigs_here
    chosen = exact or by_id or (anyv[0] if len(anyv) == 1 else [])
    return sorted(set(s.replace("_", " ").lower() for s in chosen))


def _gnomad(rec: dict, alt: str | None) -> float | None:
    for cv in rec.get("colocated_variants") or []:
        freqs = cv.get("frequencies") or {}
        f = freqs.get(alt) if alt else None
        if f is None and freqs:
            f = next(iter(freqs.values()))
        if f:
            for k in ("gnomadg", "gnomade", "gnomad", "af"):
                if k in f:
                    return float(f[k])
    return None


def _rsid(rec: dict) -> str | None:
    if str(rec.get("id", "")).lower().startswith("rs"):
        return rec["id"]
    for cv in rec.get("colocated_variants") or []:
        if str(cv.get("id", "")).startswith("rs"):
            return cv["id"]
    return None


def _choose_alt(rec: dict, alts: list[str], rsid: str | None) -> str | None:
    """For an rsID with several possible changes, pick the clinically relevant one."""
    if not alts:
        return None
    known = KNOWN_ALT.get((rsid or "").lower())
    if known in alts:
        return known
    best, best_rank = None, len(SIG_RANK)
    for cv in rec.get("colocated_variants") or []:
        for part in (cv.get("clin_sig_allele") or "").split(";"):
            if ":" in part:
                a, sig = part.split(":", 1)
                if a in alts and sig in SIG_RANK and SIG_RANK.index(sig) < best_rank:
                    best, best_rank = a, SIG_RANK.index(sig)
    return best or alts[0]


def _clinvar_from_variation(rsid: str) -> list[str]:
    """Fallback: clinical significance stored on the Ensembl variant record (sourced from ClinVar)."""
    try:
        data = _get(f"/variation/human/{rsid}")
    except Exception:
        return []
    sigs = (data or {}).get("clinical_significance") or []
    return sorted(set(str(x).replace("_", " ").lower() for x in sigs))


def categorise(clinvar: list[str], pgx: bool) -> str:
    text = " ".join(clinvar)
    if any(s in ("pathogenic", "likely pathogenic", "pathogenic/likely pathogenic") for s in clinvar):
        return "Pathogenic"
    if pgx or "drug response" in text:
        return "Drug response"
    if "uncertain" in text or "conflicting" in text:
        return "Uncertain"
    if "benign" in text:
        return "Benign"
    return "Not in ClinVar"


def interpret(q: Query, rec: dict | None) -> Finding:
    if not rec:
        return Finding(q.raw, q.sample, q.genotype, found=False)
    alleles = (rec.get("allele_string") or "").split("/")
    ref = alleles[0] if alleles else None
    rsid = _rsid(rec)
    alt = q.alt or _choose_alt(rec, alleles[1:], rsid)
    tc = _pick_transcript(rec, alt)
    pgx = PGX.get((rsid or "").lower())
    clinvar = _clinvar_for_allele(rec, alt)
    if not clinvar and rsid:
        clinvar = _clinvar_from_variation(rsid)
    phenos = []
    for t in rec.get("transcript_consequences") or []:
        for p in t.get("phenotypes") or []:
            name = p.get("phenotype") if isinstance(p, dict) else str(p)
            if name and name not in phenos:
                phenos.append(name)
    f = Finding(
        query=q.raw, sample=q.sample, genotype=q.genotype, found=True, rsid=rsid,
        chrom=str(rec.get("seq_region_name")), pos=rec.get("start"), ref=ref, alt=alt,
        gene=tc.get("gene_symbol"), transcript=tc.get("transcript_id"), protein_id=tc.get("protein_id"),
        consequence=", ".join(tc.get("consequence_terms") or [rec.get("most_severe_consequence") or ""]),
        impact=tc.get("impact"), hgvsc=tc.get("hgvsc"), hgvsp=tc.get("hgvsp"),
        protein_pos=tc.get("protein_start"), amino_acids=tc.get("amino_acids"), codons=tc.get("codons"),
        sift=tc.get("sift_prediction"), polyphen=tc.get("polyphen_prediction"),
        clinvar=clinvar, gnomad_af=_gnomad(rec, alt), phenotypes=phenos[:6],
        pgx_name=pgx[0] if pgx else None, pgx_note=pgx[1] if pgx else None,
    )
    f.category = categorise(clinvar, bool(pgx))
    return f


def analyse(text: str) -> tuple[list[Finding], list[str]]:
    queries, problems = parse_input(text)
    if not queries:
        return [], problems
    return [interpret(q, rec) for q, rec in run_vep(queries)], problems


def sequence_context(f: "Finding", flank: int = 10) -> tuple[str, str]:
    """Reference bases on the + strand either side of the variant (for the DNA zoom view)."""
    if not f.found or not f.pos:
        return "", ""
    pos, ref = int(f.pos), (f.ref or "-")
    span = 0 if ref == "-" else len(ref)
    lo, hi = max(1, pos - flank), pos + span + flank - 1
    seq = _get(f"/sequence/region/human/{f.chrom}:{lo}..{hi}:1")
    s = (seq or {}).get("seq", "").upper()
    if not s:
        return "", ""
    cut = pos - lo
    return s[:cut], s[cut + span:]


def protein_info(protein_id: str) -> tuple[int | None, list[dict]]:
    """Protein length and Pfam domains for the lollipop plot."""
    if not protein_id:
        return None, []
    seq = _get(f"/sequence/id/{protein_id}?type=protein")
    length = len(seq["seq"]) if seq and seq.get("seq") else None
    feats = _get(f"/overlap/translation/{protein_id}?feature=protein_feature;type=Pfam") or []
    domains = [{"start": d["start"], "end": d["end"], "name": d.get("description") or d.get("id", "domain")}
               for d in feats if isinstance(d, dict) and "start" in d]
    return length, domains


# ----------------------------------------------------------------------------------
# 4. Images
# ----------------------------------------------------------------------------------
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})


def _png(fig) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=180, bbox_inches="tight")
    plt.close(fig)
    return buf.getvalue()


def chromosome_map(findings: list[Finding]) -> bytes:
    """Image 1: all 24 chromosomes, each variant marked and coloured by category."""
    fig, ax = plt.subplots(figsize=(13, 5.5))
    for i, c in enumerate(CHROMS):
        ax.add_patch(FancyBboxPatch((i - 0.17, 0), 0.34, CHROM_LEN[c] / 1e6,
                                    boxstyle="round,pad=0,rounding_size=0.15",
                                    fc="#eef1f4", ec="#c3c9d0", lw=0.8))
    stack, seen = {}, set()
    for f in [f for f in findings if f.found and f.chrom in CHROM_LEN]:
        if (f.chrom, f.pos) in seen:
            continue
        seen.add((f.chrom, f.pos))
        x, y = CHROMS.index(f.chrom), f.pos / 1e6
        col = CATEGORY_COLOURS[f.category]
        ax.plot([x - 0.2, x + 0.2], [y, y], color=col, lw=3.2, solid_capstyle="round")
        k = stack.get(f.chrom, 0); stack[f.chrom] = k + 1
        ax.annotate(f.gene or f.rsid or "?", (x + 0.2, y), xytext=(x + 0.33, y + k * 10),
                    fontsize=8.5, color="#333", va="center",
                    arrowprops=dict(arrowstyle="-", color="#bbb", lw=0.6))
    ax.set_xlim(-0.7, len(CHROMS) - 0.2)
    ax.set_ylim(max(CHROM_LEN.values()) / 1e6 * 1.05, -6)
    ax.set_xticks(range(len(CHROMS))); ax.set_xticklabels(CHROMS)
    ax.set_xlabel("Chromosome"); ax.set_ylabel("Position (million bases, GRCh38)")
    ax.set_title("Where the variants sit in the genome", loc="left", fontsize=13, fontweight="bold")
    used = [c for c in CATEGORY_COLOURS if any(f.category == c for f in findings if f.found)]
    ax.legend(handles=[Patch(color=CATEGORY_COLOURS[c], label=c) for c in used],
              loc="lower right", frameon=False, fontsize=9)
    return _png(fig)


def lollipop(f: Finding, length: int | None, domains: list[dict]) -> bytes | None:
    """Image 2: the protein as a bar (with Pfam domains) and a lollipop where the mutation hits."""
    if not f.protein_pos or not length:
        return None
    fig, ax = plt.subplots(figsize=(11, 3.2))
    ax.add_patch(Rectangle((1, -0.12), length, 0.24, fc="#dfe3e8", ec="none"))
    palette = ["#2a78d4", "#4fa3a5", "#e0a31e", "#8a5cc7", "#c2577a", "#5c8a3a"]
    for i, d in enumerate(domains):
        ax.add_patch(Rectangle((d["start"], -0.2), d["end"] - d["start"], 0.4,
                               fc=palette[i % len(palette)], ec="none", alpha=0.9))
        if d["end"] - d["start"] > length * 0.06:
            ax.text((d["start"] + d["end"]) / 2, 0, d["name"][:22], ha="center", va="center",
                    fontsize=7.5, color="white", fontweight="bold")
    col = CATEGORY_COLOURS[f.category]
    ax.plot([f.protein_pos, f.protein_pos], [0.2, 0.85], color="#555", lw=1.2)
    ax.scatter([f.protein_pos], [0.9], s=260, color=col, zorder=3, edgecolor="white", lw=1.5)
    label = (f.hgvsp.split(":")[-1] if f.hgvsp else f"{f.amino_acids} at {f.protein_pos}")
    ax.text(f.protein_pos, 1.12, label, ha="center", fontsize=10, fontweight="bold", color=col)
    ax.set_xlim(-length * 0.02, length * 1.02); ax.set_ylim(-0.45, 1.35)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel(f"Amino-acid position (protein length {length} aa)")
    ax.set_title(f"{f.gene} protein: where the change hits", loc="left", fontsize=12, fontweight="bold")
    return _png(fig)


def report_card(findings: list[Finding], title: str = "GeneLens report") -> bytes:
    """Image 3: one row per variant with a colour-coded verdict badge."""
    rows = [f for f in findings if f.found]
    h = 1.3 + 0.62 * max(len(rows), 1)
    fig, ax = plt.subplots(figsize=(11, h))
    ax.set_xlim(0, 11); ax.set_ylim(h, 0); ax.axis("off")
    ax.text(0.1, 0.45, title, fontsize=14, fontweight="bold")
    ax.text(0.1, 0.85, "Synthetic / educational use only - not a diagnosis", fontsize=8.5, color="#777")
    for j, head in enumerate(["Gene", "Variant", "Copies", "Verdict", "Key fact"]):
        ax.text([0.1, 1.3, 3.6, 4.4, 6.1][j], 1.2, head, fontsize=9, color="#555", fontweight="bold")
    for i, f in enumerate(rows):
        y = 1.65 + i * 0.62
        col = CATEGORY_COLOURS[f.category]
        ax.add_patch(FancyBboxPatch((4.35, y - 0.2), 1.6, 0.4, boxstyle="round,pad=0.02,rounding_size=0.12",
                                    fc=col, ec="none"))
        copies = {"1/1": "2", "0/1": "1", "1/0": "1", "0|1": "1", "1|0": "1", "1|1": "2"}.get(f.genotype or "", "-")
        if f.pgx_name:
            fact = f"{f.pgx_name}: see drug note"
        elif f.phenotypes:
            fact = f.phenotypes[0]
        else:
            fact = (f.consequence or "").replace("_", " ")
        variant = (f.hgvsp.split(":")[-1] if f.hgvsp else (f.rsid or f"{f.chrom}:{f.pos}"))
        ax.text(0.1, y, f.gene or "-", fontsize=10, va="center", fontweight="bold")
        ax.text(1.3, y, variant[:26], fontsize=9, va="center")
        ax.text(3.75, y, copies, fontsize=10, va="center")
        ax.text(5.15, y, f.category, fontsize=8.5, va="center", ha="center", color="white", fontweight="bold")
        ax.text(6.1, y, fact[:58], fontsize=8.5, va="center", color="#333")
        ax.plot([0.1, 10.9], [y + 0.31, y + 0.31], color="#eceff2", lw=0.8)
    return _png(fig)


# ----------------------------------------------------------------------------------
# 5. Gemini explanation (grounded: only the retrieved facts are given to the model)
# ----------------------------------------------------------------------------------
def explain_with_gemini(findings: list[Finding], api_key: str, model: str = "gemini-2.5-flash") -> str:
    facts = [{k: v for k, v in f.as_dict().items() if v not in (None, [], "")} for f in findings if f.found]
    prompt = (
        "You are a genetics explainer for an EDUCATIONAL demo using SYNTHETIC data.\n"
        "Rules: use ONLY the facts in the JSON below; do not add variants, diseases, drugs or numbers "
        "that are not in it. If a field is missing, say it is not available. After each claim, name the "
        "source field in brackets, e.g. [clinvar], [pgx_note], [gnomad_af]. End with one line saying this "
        "is not a medical diagnosis and a clinical geneticist must confirm any finding.\n"
        "Write two short sections: 'For a clinician' (precise) and 'In plain language' (simple).\n\n"
        f"FACTS:\n{json.dumps(facts, indent=1)}"
    )
    url = f"https://generativelanguage.googleapis.com/v1beta/models/{model}:generateContent"
    r = requests.post(url, params={"key": api_key}, timeout=90,
                      json={"contents": [{"parts": [{"text": prompt}]}],
                            "generationConfig": {"temperature": 0.2}})
    r.raise_for_status()
    data = r.json()
    return data["candidates"][0]["content"]["parts"][0]["text"]
