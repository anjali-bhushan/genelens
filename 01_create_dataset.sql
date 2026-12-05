-- GeneLens · Step 1 · Create the project dataset
-- US location: Google's public genomics datasets (ClinVar, gnomAD) live in US,
-- and BigQuery can only join tables stored in the same location.
CREATE SCHEMA IF NOT EXISTS `engaged-ground-514809-t0.genelens` OPTIONS (location = "US");
