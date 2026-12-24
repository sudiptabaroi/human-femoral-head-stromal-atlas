# Donor information

Donor details for the two public datasets, taken from the original studies' published supplementary tables and GEO records. All information is de-identified as published.

---

## GSE253355 (Bandyopadhyay et al., *Cell* 2024; PMID 38714197)

**Source:** the study's Table S1 ("Normal Bone Marrow (NBM) Donor Metadata"), rows for the 12 donors profiled by scRNA-seq.

- All donors were patients undergoing **total hip arthroplasty for osteoarthritis / degenerative joint disease**. The authors chose them as a source of **hematologically healthy** bone marrow and sampled only morphologically normal trabecular bone away from the joint cartilage.
- They are **not bone-healthy controls**: every donor has hip osteoarthritis.
- Osteoporosis, bone marrow disease and other genetic disease were **self-reported** in a questionnaire.

| Donor | Sex | Age | Reason for surgery (as recorded) | Ethnicity | Osteoporosis (self-reported) | Bone marrow-related disease (self-reported) |
|---|---|---|---|---|---|---|
| H34 | Male | 52 | DJD | Caucasian | No | No |
| H41 | Female | 54 | R hip severe osteoarthritis | African-American | No | Yes (iron deficiency anemia) |
| H21 | Male | 57 | L hip arthritis | African-American | No | No |
| H23 | Male | 59 | Osteoarthritis | African-American | No | Yes (anemia) |
| H14 | Male | 64 | Left hip primary osteoarthritis | not recorded | No | No |
| H32 | Female | 65 | DJD | African-American | Don't know | No |
| H36 | Female | 65 | L hip severe OA | African-American | No | No |
| H35 | Female | 66 | R hip severe osteoarthritis | Caucasian | Yes | No |
| H38 | Female | 71 | L hip severe OA | African-American | No | No |
| H39 | Male | 72 | R hip severe osteoarthritis | African-American | No | No |
| H24 | Female | 73 | L hip DJD | Caucasian | Don't know | No |
| H33 | Male | 74 | DJD | Caucasian | No | No |

**Summary (12 donors):** 6 male, 6 female; age 52–74 (median 65; mean 63.0 for men, 65.7 for women); 7 African-American, 4 Caucasian, 1 not recorded; self-reported osteoporosis: 1 yes, 2 don't know, 9 no.

Sample H14 was profiled as "H14_MACS" in GEO.

---

## GSE169396 (Qiu et al., *Aging* 2021; PMID 34111027)

**Source:** the study's Supplementary Table 1; age and sex also in the GEO sample records.

- All four subjects underwent hip replacement surgery and were screened to exclude conditions affecting bone metabolism. Bone mineral density (BMD) T-scores were measured before surgery (osteoporosis: T ≤ −2.5; osteopenia: −2.5 < T < −1; healthy: T > −1).

| Sample | Sex | Age | T-score, lumbar spine | T-score, left hip | Disease state (as recorded) |
|---|---|---|---|---|---|
| S1 | Female | 61 | −3.0 | −1.9 | Osteoarthritis and osteoporosis |
| S2 | Female | 45 | −1.3 | −1.2 | Osteoarthritis and osteopenia |
| S3 | Male | 66 | not measured | not measured | Not recorded (no BMD test, due to the surgical schedule) |
| S4 | Male | 31 | +0.6 | −1.1 | Osteoarthritis and osteopenia |

**Note:** a later reanalysis of this dataset describes it as three osteoporosis patients and one non-osteoporosis patient. The original table instead records one osteoporosis, two osteopenia and one subject without a BMD measurement, all with osteoarthritis.

---

## What comparisons the donors allow

| Comparison | Possible? | Notes |
|---|---|---|
| Osteoporosis vs control | No | GSE253355: one self-reported case. GSE169396: one measured case among 4 donors and 334 mesenchymal cells after QC. All donors in both studies have osteoarthritis. |
| Male vs female | Yes, within GSE253355 | 6 vs 6 donors, similar ages. Donor is the unit of replication; power is limited. |
| Age | Yes, within GSE253355 | Ages 52–74. Better modelled as a continuous variable (with sex as a covariate) than as two small groups (65 or under: 7 donors; over 65: 5). |
| Between the two studies | No | Any difference is confounded with lab, enrichment protocol and sequencing depth. |

Points that apply to any donor-level comparison here:
- Cell-type composition differs strongly between donors (`results/tables/02_lineage_by_batch.csv`), so differences should be tested within each cell type, with composition reported separately.
- Some donors contribute few cells to some cell types, which limits per-donor pseudobulk profiles for those types.
- Ethnicity and self-reported anemia (2 donors) are recorded and should be checked for imbalance between the groups compared.
