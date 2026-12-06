# dili-rvalue-calc

[![CI](https://github.com/abdelrahmaneissawy1-ux/dili-rvalue-calc/actions/workflows/ci.yml/badge.svg)](https://github.com/abdelrahmaneissawy1-ux/dili-rvalue-calc/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-3776AB.svg)](pyproject.toml)
[![DOI](https://zenodo.org/badge/github/1485255228.svg)](https://doi.org/10.5281/zenodo.24881931)

`dili-rvalue-calc` is a zero-dependency Python library and command-line tool for biochemical phenotyping of drug-induced liver injury (DILI), KDIGO staging of drug-induced kidney injury (DIKI), adult glomerular filtration estimation, and inpatient hepatotoxic/nephrotoxic medication burden screening.

The package grew out of inpatient pharmacovigilance research examining clinical predictors and drug-drug interaction burden in hospital-acquired DILI and DIKI. It is intended for retrospective cohort annotation, pharmacovigilance dataset standardization, and educational clinical research, not bedside medical diagnosis.

## Clinical calculations and thresholds

| Domain | Metric | Formula / threshold | Primary reference |
| :--- | :--- | :--- | :--- |
| **DILI pattern** | Standard `R` ratio | `(ALT / ALT_ULN) / (ALP / ALP_ULN)`: `>= 5.0` Hepatocellular, `2.0 < R < 5.0` Mixed, `<= 2.0` Cholestatic | Danan & Benichou, *J Clin Epidemiol* 1993; EASL, *J Hepatol* 2019; Chalasani et al., *Am J Gastroenterol* 2021 |
| **DILI pattern (AST-adjusted)** | New `nR` ratio | `max(ALT / ALT_ULN, AST / AST_ULN) / (ALP / ALP_ULN)` | Robles-Diaz et al., *Gastroenterology* 2014 |
| **DILI biochemical threshold** | Case definition check | `ALT >= 5x ULN`, or `ALP >= 2x ULN`, or (`ALT >= 3x ULN` and `TBL > 2x ULN`) | Aithal et al., *Clin Pharmacol Ther* 2011; EASL 2019 |
| **Severe DILI risk** | FDA Hy's Law vs Spanish Registry `nR`-Hy's Law | `(ALT or AST >= 3x ULN)` and `TBL > 2x ULN`, plus either `ALP < 2x ULN` (FDA) or `nR >= 5.0` (Robles-Diaz) | FDA Guidance 2009; Robles-Diaz et al., 2014 |
| **DIKI / AKI severity** | KDIGO serum creatinine stage | Stage 1: `1.5-1.9x` baseline or `+>=0.3 mg/dL` in 48h; Stage 2: `2.0-2.9x`; Stage 3: `>=3.0x`, `SCr >= 4.0 mg/dL` with acute rise, or RRT | KDIGO AKI Work Group, *Kidney Int Suppl* 2012 |
| **Renal filtration** | 2021 CKD-EPI eGFR, BSA-deindexed eGFR, and Cockcroft-Gault CrCl | Race-free 2021 CKD-EPI (`mL/min/1.73 m^2`), Mosteller BSA adjustment (`mL/min`), and Cockcroft-Gault (`mL/min`) | Inker et al., *N Engl J Med* 2021; KDIGO CKD 2024; Cockcroft & Gault, *Nephron* 1976 |
| **Regimen burden** | Concomitant toxin & interaction screen | NIH LiverTox Category A/B counts, direct/hemodynamic nephrotoxins, Triple Whammy, anti-TB combinations, and vancomycin + piperacillin-tazobactam | Hoofnagle et al., *Hepatology* 2013; Lapi et al., *BMJ* 2013; Luther et al., 2018; Miano et al., 2022 |

## Methodological controversies handled explicitly

Clinical consensus is incomplete across three diagnostic boundaries implemented in this package. Rather than forcing a single opaque rule, `dili-rvalue-calc` computes competing definitions side by side so investigators can run sensitivity analyses:

1. **Standard `R` and FDA Hy's Law versus `nR`-based Hy's Law:** FDA regulatory guidance restricts biochemical Hy's Law screening to cases with `ALP < 2x ULN` to exclude primary cholestasis (FDA, 2009). Analyzing the Spanish DILI Registry, Robles-Diaz et al. (*Gastroenterology* 2014;147:109-118) showed that secondary ALP rises above `2x ULN` occur in genuine acute hepatocellular necrosis and that substituting `nR >= 5.0` improved acute liver failure prediction sensitivity without sacrificing specificity. Conversely, EASL guidelines (*J Hepatol* 2019;70:1222-1261) and RUCAM updates (Danan & Teschke, *Int J Mol Sci* 2016;17:14) caution that substituting AST into `nR` can misclassify skeletal or cardiac muscle AST release as hepatocellular injury when non-hepatic sources are not excluded.
2. **Cockcroft-Gault CrCl versus race-free 2021 CKD-EPI eGFR for renal drug dosing:** KDIGO (2024) and the NKF-ASN Task Force (Inker et al., *N Engl J Med* 2021;385:1737-1749) recommend the race-free 2021 CKD-EPI equation for GFR assessment and BSA-deindexed eGFR (`eGFR * BSA / 1.73`) when adjusting renally cleared medications in patients at body-size extremes. Many legacy FDA package inserts (for example, aminoglycosides, vancomycin, and direct oral anticoagulants) still specify Cockcroft-Gault thresholds derived before IDMS creatinine standardization, creating discordance at dosing cutoffs in elderly or sarcopenic inpatients. Both values are output together.
3. **Vancomycin plus piperacillin-tazobactam creatinine elevation:** Meta-analyses of serum creatinine endpoints report higher Stage 1-2 AKI rates with vancomycin plus piperacillin-tazobactam than with vancomycin plus cefepime or meropenem (Luther et al., *Crit Care Med* 2018;46:12-20). Prospective biomarker data using cystatin C and blood urea nitrogen indicate that much of this early creatinine rise reflects competitive inhibition of renal tubular OAT1/OAT3 and MATE creatinine secretion ("pseudonephrotoxicity") rather than true nephron loss or higher 30-day mortality (Miano et al., *Intensive Care Med* 2022;48:1144-1155). The regimen module flags this pair with a prompt to consider cystatin C verification.

## Installation

```bash
git clone https://github.com/abdelrahmaneissawy1-ux/dili-rvalue-calc.git
cd dili-rvalue-calc
python3 -m pip install -e .
```

## Command-line usage

### Single patient evaluation

```bash
dili-calc single \
  --alt 560 --alt-uln 40 \
  --alp 144 --alp-uln 120 \
  --ast 440 --ast-uln 40 \
  --tbl 3.6 --tbl-uln 1.2 \
  --scr-current 2.05 --scr-baseline 0.85 \
  --age 69 --sex F --weight-kg 72 --height-cm 160 \
  --meds "ibuprofen,ramipril,furosemide,isoniazid,rifampicin"
```

### Batch CSV cohort annotation

```bash
dili-calc cohort examples/sample_inpatient_cohort.csv \
  -o annotated_cohort.csv \
  --summary cohort_summary.json
```

Running the example cohort (`examples/sample_inpatient_cohort.csv`) classifies 6 synthetic inpatient admissions (including `PT-002`, which demonstrates divergence between FDA Hy's Law and Robles-Diaz `nR`-Hy's Law when `AST = 12x ULN` and `ALP = 2.1x ULN`).

## Python API

```python
from dili_rvalue_calc import (
    assess_regimen_burden,
    calculate_renal_function,
    evaluate_diki,
    evaluate_dili,
)

dili = evaluate_dili(alt=560, alt_uln=40, alp=144, alp_uln=120, ast=440, ast_uln=40, tbl=3.6, tbl_uln=1.2)
print(dili.r_value, dili.pattern, dili.fda_hys_law_biochemical)
# 11.667 Hepatocellular True

diki = evaluate_diki(scr_current=2.05, scr_baseline=0.85, within_48h=True)
renal = calculate_renal_function(scr_mg_dl=2.05, age_years=69, sex="F", weight_kg=72, height_cm=160)
burden = assess_regimen_burden(["ibuprofen", "ramipril", "furosemide"])

print(diki.kdigo_aki_stage, renal.ckd_epi_2021_egfr, burden.interaction_flags)
```

## Running tests

```bash
python3 -m unittest discover -s tests -v
```

## Disclaimer

This software is provided strictly for academic research, pharmacovigilance cohort analysis, and educational use under the MIT License. Biochemical thresholds such as Hy's Law and KDIGO creatinine criteria require clinical exclusion of competing etiologies (viral hepatitis, biliary obstruction, shock/ischemia, post-renal obstruction) by qualified clinicians.
