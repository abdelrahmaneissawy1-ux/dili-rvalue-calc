"""Nephrotoxicity (DIKI) KDIGO staging and adult glomerular filtration equations.

References:
- Kidney Disease: Improving Global Outcomes (KDIGO) Acute Kidney Injury Work Group.
  KDIGO Clinical Practice Guideline for Acute Kidney Injury. Kidney Int Suppl. 2012;2(1):1-138.
- Inker LA, Eneanya ND, Coresh J, et al. New creatinine- and cystatin C-based equations
  to estimate GFR without race. N Engl J Med. 2021;385(19):1737-1749.
- KDIGO 2024 Clinical Practice Guideline for the Evaluation and Management of
  Chronic Kidney Disease. Kidney Int. 2024;105(4S):S117-S314.
- Cockcroft DW, Gault MH. Prediction of creatinine clearance from serum creatinine.
  Nephron. 1976;16(1):31-41.
- Mosteller RD. Simplified calculation of body-surface area. N Engl J Med. 1987;317(17):1098.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Literal, Optional

Sex = Literal["M", "F"]


@dataclass(frozen=True)
class DIKIResult:
    """KDIGO 2012 serum creatinine staging for suspected drug-induced kidney injury."""

    scr_current_mg_dl: float
    scr_baseline_mg_dl: float
    scr_ratio: float
    scr_delta_mg_dl: float
    kdigo_aki_stage: int
    aki_detected: bool

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass(frozen=True)
class RenalFunctionResult:
    """Adult glomerular filtration estimates across clinical staging and dosing equations."""

    ckd_epi_2021_egfr: float
    cockcroft_gault_crcl_ml_min: Optional[float]
    bsa_m2: Optional[float]
    deindexed_ckd_epi_ml_min: Optional[float]

    def to_dict(self) -> dict:
        return asdict(self)


def _normalize_sex(sex: str) -> Sex:
    cleaned = sex.strip().upper()
    if cleaned in {"F", "FEMALE"}:
        return "F"
    if cleaned in {"M", "MALE"}:
        return "M"
    raise ValueError("sex must be 'M'/'male' or 'F'/'female'.")


def evaluate_diki(
    scr_current: float,
    scr_baseline: float,
    *,
    within_48h: bool = True,
    scr_48h_increase: Optional[float] = None,
    on_rrt: bool = False,
) -> DIKIResult:
    """Stage acute kidney injury using KDIGO 2012 serum creatinine criteria.

    Args:
        scr_current: Current serum creatinine in mg/dL.
        scr_baseline: Baseline serum creatinine in mg/dL (within prior 7 days).
        within_48h: Whether the rise from baseline occurred within 48 hours.
        scr_48h_increase: Explicit 48-hour serum creatinine increase (mg/dL) if distinct
            from (scr_current - scr_baseline).
        on_rrt: Whether renal replacement therapy (dialysis) has been initiated.

    Returns:
        DIKIResult with KDIGO stage (0, 1, 2, or 3) and creatinine deltas.
    """
    if scr_current <= 0 or scr_baseline <= 0:
        raise ValueError("scr_current and scr_baseline must both be > 0 mg/dL.")

    ratio = round(scr_current / scr_baseline, 9)
    delta = round(scr_current - scr_baseline, 9)
    acute_48h_delta = (
        round(scr_48h_increase, 9)
        if scr_48h_increase is not None
        else (delta if within_48h else 0.0)
    )

    meets_any_aki = ratio >= 1.5 or acute_48h_delta >= 0.3 or on_rrt

    stage = 0
    if on_rrt or ratio >= 3.0 or (scr_current >= 4.0 and (acute_48h_delta >= 0.3 or ratio >= 1.5)):
        stage = 3
    elif ratio >= 2.0:
        stage = 2
    elif meets_any_aki:
        stage = 1

    return DIKIResult(
        scr_current_mg_dl=round(scr_current, 3),
        scr_baseline_mg_dl=round(scr_baseline, 3),
        scr_ratio=round(ratio, 3),
        scr_delta_mg_dl=round(delta, 3),
        kdigo_aki_stage=stage,
        aki_detected=stage > 0,
    )


def calculate_renal_function(
    scr_mg_dl: float,
    age_years: float,
    sex: str,
    *,
    weight_kg: Optional[float] = None,
    height_cm: Optional[float] = None,
) -> RenalFunctionResult:
    """Compute race-free 2021 CKD-EPI eGFR, Cockcroft-Gault CrCl, and BSA-deindexed eGFR.

    Args:
        scr_mg_dl: Serum creatinine in mg/dL.
        age_years: Adult patient age in years (must be >= 18).
        sex: Biological sex ('M'/'male' or 'F'/'female').
        weight_kg: Optional total body weight in kg (required for Cockcroft-Gault CrCl).
        height_cm: Optional height in cm (used with weight_kg to de-index eGFR via Mosteller BSA).

    Returns:
        RenalFunctionResult with indexed eGFR (mL/min/1.73 m^2) and mL/min dosing estimates.
    """
    if scr_mg_dl <= 0:
        raise ValueError("scr_mg_dl must be > 0.")
    if age_years < 18:
        raise ValueError("2021 CKD-EPI and Cockcroft-Gault adult equations require age_years >= 18.")
    if weight_kg is not None and weight_kg <= 0:
        raise ValueError("weight_kg must be > 0 when provided.")
    if height_cm is not None and height_cm <= 0:
        raise ValueError("height_cm must be > 0 when provided.")

    norm_sex = _normalize_sex(sex)

    # Inker et al., N Engl J Med 2021;385:1737-1749 (2021 race-free CKD-EPI creatinine)
    if norm_sex == "F":
        kappa = 0.7
        alpha = -0.241
        sex_multiplier = 1.012
    else:
        kappa = 0.9
        alpha = -0.302
        sex_multiplier = 1.0

    scr_over_k = scr_mg_dl / kappa
    egfr_2021 = (
        142.0
        * (min(scr_over_k, 1.0) ** alpha)
        * (max(scr_over_k, 1.0) ** -1.200)
        * (0.9938 ** age_years)
        * sex_multiplier
    )

    cg_crcl: Optional[float] = None
    if weight_kg is not None:
        cg_crcl = ((140.0 - age_years) * weight_kg) / (72.0 * scr_mg_dl)
        if norm_sex == "F":
            cg_crcl *= 0.85

    bsa_m2: Optional[float] = None
    deindexed_egfr: Optional[float] = None
    if weight_kg is not None and height_cm is not None:
        bsa_m2 = math.sqrt((height_cm * weight_kg) / 3600.0)
        deindexed_egfr = egfr_2021 * (bsa_m2 / 1.73)

    return RenalFunctionResult(
        ckd_epi_2021_egfr=round(egfr_2021, 2),
        cockcroft_gault_crcl_ml_min=round(cg_crcl, 2) if cg_crcl is not None else None,
        bsa_m2=round(bsa_m2, 3) if bsa_m2 is not None else None,
        deindexed_ckd_epi_ml_min=round(deindexed_egfr, 2) if deindexed_egfr is not None else None,
    )
