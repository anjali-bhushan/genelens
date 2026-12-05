-- GeneLens · Step 2b · Verify each catalogue variant against ClinVar (GRCh38, 2018-07 snapshot)
-- Pulls exact position/letters/gene/significance and flags OK / GENE MISMATCH / NOT IN CLINVAR
CREATE OR REPLACE TABLE `engaged-ground-514809-t0.genelens.verified_variants` AS
WITH clinvar AS (
  SELECT
    CONCAT('rs', rs)                  AS rsid,
    reference_name                    AS chrom,
    start_position + 1                AS pos,      -- BigQuery 0-based -> VCF 1-based
    reference_bases                   AS ref,
    alt.alt                           AS alt,
    GENEINFO                          AS clinvar_gene,
    ARRAY_TO_STRING(CLNSIG, ', ')     AS clinical_significance,
    ARRAY_TO_STRING(CLNDN, ', ')      AS condition,
    ARRAY_TO_STRING(CLNREVSTAT, ', ') AS evidence_level
  FROM `bigquery-public-data.human_variant_annotation.ncbi_clinvar_hg38_20180701`,
       UNNEST(RS) AS rs,
       UNNEST(alternate_bases) AS alt
)
SELECT
  c.*,
  v.chrom, v.pos, v.ref, v.alt,
  v.clinvar_gene, v.clinical_significance, v.condition, v.evidence_level,
  CASE
    WHEN v.rsid IS NULL THEN 'NOT IN CLINVAR'
    WHEN STRPOS(v.clinvar_gene, CONCAT(c.expected_gene, ':')) = 0 THEN 'GENE MISMATCH'
    ELSE 'OK'
  END AS status
FROM `engaged-ground-514809-t0.genelens.variant_catalogue` c
LEFT JOIN clinvar v ON v.rsid = c.rsid
QUALIFY ROW_NUMBER() OVER (
  PARTITION BY c.rsid
  ORDER BY (v.alt = c.alt_wanted) DESC, LENGTH(v.alt)
) = 1;
