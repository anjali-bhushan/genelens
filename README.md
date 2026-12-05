# 🧬 GeneLens — gene variant detection & interpretation

Enter DNA variants (rsIDs, positions, VCF lines, or a BigQuery export). GeneLens finds the gene,
what the change does to the protein, whether it is known to cause disease or change drug response,
and shows it on three images: a **report card**, a **genome map** and a **protein (lollipop) view**.

> ⚠️ Educational / research demo using synthetic patients and public reference data. **Not a diagnostic tool.**

## How it works
| Step | Tool | What happens |
|---|---|---|
| 1. Test data | **BigQuery** | 16 well-known variants validated against ClinVar (16/16 OK); 6 synthetic patients, 18 planted variants (`sql/`) |
| 2. Input | Streamlit | rsID · `11:5227002 T>A` · VCF lines/upload · CSV exported from BigQuery |
| 3. Detect | **Ensembl VEP** (live API) | position, gene, consequence, protein change, SIFT/PolyPhen, ClinVar significance, gnomAD frequency |
| 4. Interpret | rules + CPIC summaries | verdict: Pathogenic · Drug response · Uncertain · Benign · Not in ClinVar |
| 5. Visualise | matplotlib | report card · genome map · protein lollipop with Pfam domains |
| 6. Explain | **Gemini** (optional) | plain-language summary built **only** from retrieved facts, each claim tagged with its source field |

## Key findings so far
- 16/16 test variants validated against ClinVar (GRCh38) before use.
- BRCA1 in ClinVar (2018-07 snapshot): 6,440 records — 34% pathogenic, 30% uncertain significance.
- Data-quality catch: an early query silently dropped variants without rsIDs and truncated results (496 records),
  which flipped the conclusion to "mostly benign". Fixing the join recovered all 6,440.

## Run it
```bash
pip install -r requirements.txt
streamlit run app.py
```
Optional Gemini explanation: set `GEMINI_API_KEY` (free key from Google AI Studio) as an environment variable or
Streamlit secret. `GEMINI_MODEL` can override the default model name.

## Limitations
- ClinVar labels change over time; the BigQuery public copy is a 2018 snapshot (the app's live lookup uses current Ensembl data).
- Pharmacogenomic notes are short summaries of CPIC guidelines, not dosing advice. CYP2D6 is excluded (copy-number/structural variants).
- Synthetic patients only; a real deployment would need consented data, in-region storage (e.g. under India's DPDP Act) and clinical validation.

## Data sources
Ensembl REST API / VEP · NCBI ClinVar · gnomAD · Pfam · CPIC guidelines · Google BigQuery public datasets.
