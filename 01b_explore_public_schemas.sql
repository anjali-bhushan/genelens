-- GeneLens · Step 1b · Inspect ClinVar columns and gnomAD tables (reads metadata only, ~free)
SELECT 'ClinVar column' AS what, column_name AS name, data_type AS detail
FROM `bigquery-public-data.human_variant_annotation.INFORMATION_SCHEMA.COLUMNS`
WHERE table_name = 'ncbi_clinvar_hg38_20180701'
UNION ALL
SELECT 'gnomAD table', table_name, ''
FROM `bigquery-public-data.gnomAD.INFORMATION_SCHEMA.TABLES`
WHERE table_name LIKE 'v3%'
ORDER BY what, name;
