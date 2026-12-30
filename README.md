# 180-day cancer-specific mortality in adrenocortical carcinoma

This repository contains the prediction equation and analysis scripts for the SEER 17 study of adults with malignant adrenocortical carcinoma (ACC). The outcome is death attributed to ACC through day 180 after diagnosis. Death from another cause is a competing event.

## Predict an individual probability

Run from the directory containing `predict.R` and `parameters.csv`. This example requires only base R. The CSV contains the full-precision model constants, standardization values and coefficients.

```r
source("predict.R")
example_case <- data.frame(
  age = 58, sex = "Female", marital = "Married", size = 105,
  stage = "Localized", bone = "No", brain = "No", liver = "No", lung = "No"
)
predict_acc180(example_case)
# 0.079814400507
```

The function returns one probability per row. Supply age in years (18 or older, capped at 85) and measured tumor diameter in millimeters (1 to 300). Enter an unmeasured size as `NA_real_`. The equation imputes 105 mm and retains the missingness indicator.

| Predictor | Harmonized values |
| --- | --- |
| sex | Female, Male, Unknown |
| marital | Married, Single, Divorced, Widowed, Separated, Partner, Unknown |
| stage | Localized, Regional, Distant, Unknown |
| bone, brain, liver, lung | No, Yes, Unknown for each site at diagnosis |

Unrecognized category labels map to Unknown. Use the exact capitalization above. The example is synthetic. Independent validation is needed before clinical use.

## Reproduce the study

The analysis used R 4.5.2 and the following package versions, with their dependencies.

| Package | Version |
| --- | --- |
| brglm2 | 1.1.1 |
| detectseparation | 0.4.0 |
| lpSolveAPI | 5.5.2.0-17.15 |
| glmnet | 5.2 |
| survival | 3.8-12 |
| randomForestSRC | 3.9.0 |
| xgboost | 3.2.1.1 |

`glmnet >= 5.0` is required for the `control = list(...)` argument in `development.R`.

SEER records are excluded under the National Cancer Institute (NCI) Data Use Agreement. For authorized reproduction, create `data_raw/` and place the SEER*Stat formatted case listing at `data_raw/ACC_index_SEER17_2000_2023_formatted.csv`. Use UTF-8, the original row order and formatted value labels. Retain leading zeros in surgery codes. The study export covers malignant histology 8370/3 at C74.0 and C74.9. The script applies the 2010-2022 year restriction and selects the first eligible record per adult.

Use these column names exactly. Extra columns are ignored.

| Purpose | Columns |
| --- | --- |
| Record order | `Patient ID`, `Year of diagnosis`, `Sequence number`, `Record number recode` |
| Eligibility | `Primary Site - labeled`, `Histologic Type ICD-O-3`, `Behavior code ICD-O-3`, `ICD-O-3 Hist/behav`, `Type of Reporting Source` |
| Endpoints | `Survival Days`, `Vital status recode (study cutoff used)`, `SEER cause-specific death classification`, `SEER other cause of death classification` |
| Demographics | `Age recode with single ages and 85+`, `Sex (no total)`, `Marital status at diagnosis` |
| Tumor | `Tumor Size Over Time Recode (1988+)`, `Combined Summary Stage with Expanded Regional Codes (2004+)` |
| Metastasis | `SEER Combined Mets at DX-bone (2010+)`, `SEER Combined Mets at DX-brain (2010+)`, `SEER Combined Mets at DX-liver (2010+)`, `SEER Combined Mets at DX-lung (2010+)` |
| First-course treatment, `sensitivity.R` only | `RX Summ--Surg Prim Site (1998-2022)`, `RX Summ--Surg Prim Site 2023 (2023+)`, `Reason no cancer-directed surgery`, `Radiation recode`, `Chemotherapy recode (yes, no/unk)` |

Run each command from this directory in the order shown. The analysis scripts load `config.R` automatically. Reproduction assumes the original study population and checks its size and event counts. `development.R` fits the candidate models and can take substantial time.

```sh
Rscript --vanilla cohort.R
Rscript --vanilla development.R
Rscript --vanilla validation.R
Rscript --vanilla sensitivity.R
Rscript --vanilla shap.R
```

1. `cohort.R` constructs the cohort and stratified partitions for 716 development patients (2010-2017) and reserves 584 temporal validation patients (2018-2022).
2. `development.R` compares eight candidates in ten repeats of five outer folds. Three repeats of three inner folds select tuning parameters and calibration using cross-fitted predictions. The script applies the one-standard-error rule and refits the selected model and benchmarks in development.
3. `validation.R` evaluates fixed predictions using inverse censoring weights and Aalen-Johansen incidence. It estimates calibration, discrimination, classification and net benefit with 2,000 shared patient bootstrap draws. Classification uses strict inequalities at development tertiles. Decision curves use inclusive thresholds.
4. `sensitivity.R` omits brain metastasis and separately adds retrospective first-course treatment. Both models use the original partitions and paired validation draws. The treatment model uses information collected after diagnosis.
5. `shap.R` enumerates the 512 predictor subsets for interventional SHAP on the probability scale. It compares the full development background with five samples of 100 and explains two synthetic profiles.

`cohort.R` creates `results/`. Subsequent runs replace corresponding outputs. Keep raw records and generated results in the authorized environment. Intermediate R objects and some outputs contain individual-level information.

## Repository files

- `LICENSE` contains the MIT License.
- `CITATION.cff` provides citation metadata for the software.

## License

The scripts and prediction parameters are available under the [MIT License](LICENSE).
