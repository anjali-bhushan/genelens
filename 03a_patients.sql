-- GeneLens · Step 3a · Synthetic patients and the clinical story each should reveal (answer key)
CREATE OR REPLACE TABLE `engaged-ground-514809-t0.genelens.patients` AS
SELECT * FROM UNNEST([
  STRUCT('GL-P001' AS patient_id, 'Sickle cell disease; reduced clopidogrel activation (carrier of CYP2C19*2)' AS story),
  STRUCT('GL-P002', 'BRCA1 carrier; high chemotherapy toxicity risk (DPYD, TPMT)'),
  STRUCT('GL-P003', 'Familial defective ApoB; statin myopathy risk; warfarin sensitive'),
  STRUCT('GL-P004', 'Cystic fibrosis (F508del, two copies); CYP2C19 poor metaboliser; protective PCSK9 variant'),
  STRUCT('GL-P005', 'Tooth agenesis (WNT10A); TP53 Li-Fraumeni variant; CYP2C19*17 and CYP2C9*3'),
  STRUCT('GL-P006', 'Control: only a common background variant, nothing clinically significant')
]);
