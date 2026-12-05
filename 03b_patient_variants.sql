-- GeneLens · Step 3b · Plant verified variants into patients (genotype 0/1 = one copy, 1/1 = two copies)
-- Only raw DNA facts are copied (no ClinVar labels) so the agent must look meaning up itself.
CREATE OR REPLACE TABLE `engaged-ground-514809-t0.genelens.patient_variants` AS
WITH planted AS (
  SELECT * FROM UNNEST([
    STRUCT('GL-P001' AS patient_id, 'rs334' AS rsid, '1/1' AS genotype),
    STRUCT('GL-P001', 'rs4244285',   '0/1'),
    STRUCT('GL-P001', 'rs1801133',   '0/1'),
    STRUCT('GL-P002', 'rs80357906',  '0/1'),
    STRUCT('GL-P002', 'rs3918290',   '0/1'),
    STRUCT('GL-P002', 'rs1142345',   '0/1'),
    STRUCT('GL-P003', 'rs5742904',   '0/1'),
    STRUCT('GL-P003', 'rs4149056',   '0/1'),
    STRUCT('GL-P003', 'rs1799853',   '0/1'),
    STRUCT('GL-P003', 'rs9923231',   '1/1'),
    STRUCT('GL-P004', 'rs113993960', '1/1'),
    STRUCT('GL-P004', 'rs4244285',   '1/1'),
    STRUCT('GL-P004', 'rs11591147',  '0/1'),
    STRUCT('GL-P005', 'rs121908120', '1/1'),
    STRUCT('GL-P005', 'rs28934578',  '0/1'),
    STRUCT('GL-P005', 'rs12248560',  '0/1'),
    STRUCT('GL-P005', 'rs1057910',   '0/1'),
    STRUCT('GL-P006', 'rs1801133',   '1/1')
  ])
)
SELECT
  p.patient_id, p.rsid, p.genotype,
  v.expected_gene AS gene, v.module, v.label,
  v.chrom, v.pos, v.ref, v.alt
FROM planted p
JOIN `engaged-ground-514809-t0.genelens.verified_variants` v USING (rsid);
