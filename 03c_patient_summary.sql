-- GeneLens · Step 3c · One row per patient (result: 6 patients, 18 variants)
SELECT
  patient_id,
  COUNT(*)                                                    AS variants,
  STRING_AGG(CONCAT(gene, ' ', genotype), ', ' ORDER BY gene) AS genes
FROM `engaged-ground-514809-t0.genelens.patient_variants`
GROUP BY patient_id
ORDER BY patient_id;
