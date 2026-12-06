"""Hepatotoxicity (DILI) pattern classification, case thresholds, and Hy's Law screening.

References:
- Danan G, Benichou C. Causality assessment of adverse reactions to drugs I.
  J Clin Epidemiol. 1993;46(11):1323-1330.
- Aithal GP, Watkins PB, Andrade RJ, et al. Case definition and phenotype
  standardization in drug-induced liver injury. Clin Pharmacol Ther. 2011;89(6):806-815.
- Robles-Diaz M, Lucena MI, Kaplowitz N, et al. Use of Hy's law and a new
  composite algorithm to predict acute liver failure in patients with
  drug-induced liver injury. Gastroenterology. 2014;147(1):109-118.
- European Association for the Study of the Liver (EASL). Clinical Practice
  Guidelines: Drug-induced liver injury. J Hepatol. 2019;70(6):1222-1261.
- Chalasani NP, Maddur H, Russo MW, Wong RJ, Reddy KR. ACG Clinical Guideline:
  Diagnosis and Management of Idiosyncratic Drug-Induced Liver Injury.
  Am J Gastroenterol. 2021;116(5):878-898.
- U.S. Food and Drug Administration (FDA). Guidance for Industry: Drug-Induced
  Liver Injury: Premarketing Clinical Evaluation. July 2009.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Literal, Optional

DILIPattern = Literal["Hepatocellular", "Mixed", "Cholestatic"]


@dataclass(frozen=True)
class DILIResult:
    """Structured biochemical evaluation of suspected drug-induced liver injury."""

    alt_x_uln: float
    alp_x_uln: float
    ast_x_uln: Optional[float]
    tbl_x_uln: Optional[float]
    r_value: float
    pattern: DILIPattern
    nr_value: Optional[float]
    nr_pattern: Optional[DILIPattern]
    meets_easl_dili_threshold: bool
    fda_hys_law_biochemical: bool
    robles_diaz_nr_hys_law: bool

    def to_dict(self) -> dict:
        return asdict(self)


def classify_r_pattern(r_val: float) -> DILIPattern:
    """Classify liver injury pattern from an R or nR ratio (EASL 2019; ACG 2021)."""
    if r_val >= 5.0:
        return "Hepatocellular"
    if r_val <= 2.0:
        return "Cholestatic"
    return "Mixed"


def evaluate_dili(
    alt: float,
    alt_uln: float,
    alp: float,
    alp_uln: float,
    *,
    ast: Optional[float] = None,
    ast_uln: Optional[float] = None,
    tbl: Optional[float] = None,
    tbl_uln: Optional[float] = None,
) -> DILIResult:
    """Compute R-value, nR-value, EASL/Aithal case thresholds, and Hy's Law flags.

    Args:
        alt: Measured serum alanine aminotransferase (U/L).
        alt_uln: Laboratory upper limit of normal for ALT (U/L).
        alp: Measured serum alkaline phosphatase (U/L).
        alp_uln: Laboratory upper limit of normal for ALP (U/L).
        ast: Optional measured serum aspartate aminotransferase (U/L).
        ast_uln: Optional laboratory upper limit of normal for AST (U/L).
        tbl: Optional measured total bilirubin (mg/dL or umol/L, matching tbl_uln).
        tbl_uln: Optional laboratory upper limit of normal for total bilirubin.

    Returns:
        DILIResult containing normalized ratios, injury pattern, and risk flags.
    """
    if alt < 0 or alp <= 0:
        raise ValueError("ALT must be >= 0 and ALP must be > 0 to compute a finite R-value.")
    if alt_uln <= 0 or alp_uln <= 0:
        raise ValueError("Upper limits of normal (alt_uln, alp_uln) must be > 0.")
    if (ast is None) != (ast_uln is None):
        raise ValueError("Both ast and ast_uln must be provided together, or both omitted.")
    if ast is not None and (ast < 0 or (ast_uln is not None and ast_uln <= 0)):
        raise ValueError("AST must be >= 0 and ast_uln must be > 0.")
    if (tbl is None) != (tbl_uln is None):
        raise ValueError("Both tbl and tbl_uln must be provided together, or both omitted.")
    if tbl is not None and (tbl < 0 or (tbl_uln is not None and tbl_uln <= 0)):
        raise ValueError("Total bilirubin must be >= 0 and tbl_uln must be > 0.")

    alt_ratio = round(alt / alt_uln, 9)
    alp_ratio = round(alp / alp_uln, 9)
    r_val = round(alt_ratio / alp_ratio, 9)
    pattern = classify_r_pattern(r_val)

    ast_ratio: Optional[float] = None
    nr_val: Optional[float] = None
    nr_pattern: Optional[DILIPattern] = None
    if ast is not None and ast_uln is not None:
        ast_ratio = round(ast / ast_uln, 9)
        nr_val = round(max(alt_ratio, ast_ratio) / alp_ratio, 9)
        nr_pattern = classify_r_pattern(nr_val)

    tbl_ratio: Optional[float] = None
    if tbl is not None and tbl_uln is not None:
        tbl_ratio = round(tbl / tbl_uln, 9)

    # Aithal et al. (2011) & EASL (2019) DILI biochemical case criteria:
    # ALT >= 5x ULN, OR ALP >= 2x ULN, OR (ALT >= 3x ULN and TBL > 2x ULN)
    meets_threshold = (
        alt_ratio >= 5.0
        or alp_ratio >= 2.0
        or (alt_ratio >= 3.0 and tbl_ratio is not None and tbl_ratio > 2.0)
    )

    transaminase_3x = alt_ratio >= 3.0 or (ast_ratio is not None and ast_ratio >= 3.0)
    bilirubin_gt_2x = tbl_ratio is not None and tbl_ratio > 2.0

    # FDA (2009) biochemical Hy's Law criteria require ALP < 2x ULN to exclude cholestasis
    fda_hys_law = bool(transaminase_3x and bilirubin_gt_2x and alp_ratio < 2.0)

    # Robles-Diaz et al. (2014) Spanish DILI Registry nR-based Hy's Law uses nR >= 5.0 (or R >= 5.0)
    effective_nr = nr_val if nr_val is not None else r_val
    nr_hys_law = bool(transaminase_3x and bilirubin_gt_2x and effective_nr >= 5.0)

    return DILIResult(
        alt_x_uln=round(alt_ratio, 3),
        alp_x_uln=round(alp_ratio, 3),
        ast_x_uln=round(ast_ratio, 3) if ast_ratio is not None else None,
        tbl_x_uln=round(tbl_ratio, 3) if tbl_ratio is not None else None,
        r_value=round(r_val, 3),
        pattern=pattern,
        nr_value=round(nr_val, 3) if nr_val is not None else None,
        nr_pattern=nr_pattern,
        meets_easl_dili_threshold=meets_threshold,
        fda_hys_law_biochemical=fda_hys_law,
        robles_diaz_nr_hys_law=nr_hys_law,
    )
