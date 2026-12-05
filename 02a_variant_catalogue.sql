-- GeneLens · Step 2a · Catalogue of well-documented variants to plant in synthetic patients
-- alt_wanted = NULL for indels (take ClinVar's own representation)
CREATE OR REPLACE TABLE `engaged-ground-514809-t0.genelens.variant_catalogue` AS
SELECT * FROM UNNEST([
  STRUCT('rs334' AS rsid, 'HBB' AS expected_gene, 'A' AS alt_wanted, 'Inherited disease' AS module, 'HBB Glu7Val (sickle cell)' AS label),
  STRUCT('rs113993960','CFTR',    CAST(NULL AS STRING),'Inherited disease',  'CFTR F508del (cystic fibrosis)'),
  STRUCT('rs80357906', 'BRCA1',   CAST(NULL AS STRING),'Hereditary cancer',  'BRCA1 c.5266dupC'),
  STRUCT('rs28934578', 'TP53',    'T',                 'Hereditary cancer',  'TP53 R175H'),
  STRUCT('rs5742904',  'APOB',    'T',                 'Cardiovascular',     'APOB R3527Q (familial defective ApoB)'),
  STRUCT('rs11591147', 'PCSK9',   'T',                 'Cardiovascular',     'PCSK9 R46L (lower LDL)'),
  STRUCT('rs4244285',  'CYP2C19', 'A',                 'Pharmacogenomics',   'CYP2C19*2 (clopidogrel)'),
  STRUCT('rs12248560', 'CYP2C19', 'T',                 'Pharmacogenomics',   'CYP2C19*17'),
  STRUCT('rs1799853',  'CYP2C9',  'T',                 'Pharmacogenomics',   'CYP2C9*2 (warfarin)'),
  STRUCT('rs1057910',  'CYP2C9',  'C',                 'Pharmacogenomics',   'CYP2C9*3 (warfarin)'),
  STRUCT('rs9923231',  'VKORC1',  'T',                 'Pharmacogenomics',   'VKORC1 -1639G>A (warfarin)'),
  STRUCT('rs4149056',  'SLCO1B1', 'C',                 'Pharmacogenomics',   'SLCO1B1*5 (statin myopathy)'),
  STRUCT('rs3918290',  'DPYD',    'T',                 'Pharmacogenomics',   'DPYD*2A (fluoropyrimidines)'),
  STRUCT('rs1142345',  'TPMT',    'C',                 'Pharmacogenomics',   'TPMT*3C (thiopurines)'),
  STRUCT('rs121908120','WNT10A',  'T',                 'Dental/craniofacial','WNT10A F228I (tooth agenesis)'),
  STRUCT('rs1801133',  'MTHFR',   'A',                 'Background',         'MTHFR C677T (common)')
]);
