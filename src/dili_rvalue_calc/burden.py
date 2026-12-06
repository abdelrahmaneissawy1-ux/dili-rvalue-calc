"""Inpatient hepatotoxic and nephrotoxic regimen burden and synergistic interaction checks.

References:
- Hoofnagle JH, Serrano J, Knoben JE, Navarro VJ. LiverTox: a website on drug-induced
  liver injury. Hepatology. 2013;57(3):873-874 (Likelihood Categories A and B).
- Lapi F, Azoulay L, Yin H, Nessim SJ, Suissa S. Concurrent use of diuretics,
  angiotensin converting enzyme inhibitors, and angiotensin receptor blockers with
  non-steroidal anti-inflammatory drugs and risk of acute kidney injury: nested
  case-control study. BMJ. 2013;346:e8525.
- Awdishu L, Mehta RL. The 6R's of drug induced nephrotoxicity.
  BMC Nephrol. 2017;18(1):124.
- Luther MK, Timbrook TT, Caffrey AR, Dosa D, Lodise TP, LaPlante KL.
  Vancomycin plus piperacillin-tazobactam and acute kidney injury in adults:
  a systematic review and meta-analysis. Crit Care Med. 2018;46(1):12-20.
- Miano TA, Hennessy S, Yang W, et al. Association of vancomycin plus
  piperacillin-tazobactam with early changes in creatinine versus cystatin C in
  critically ill adults (pseudonephrotoxicity assessment). Intensive Care Med. 2022;48(9):1144-1155.
- Tostmann A, Boeree MJ, Aarnoutse RE, de Lange WC, van der Ven AJ, Dekhuijzen R.
  Antituberculosis drug-induced hepatotoxicity: concise up-to-date review.
  J Gastroenterol Hepatol. 2008;23(2):192-202.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Iterable, List

# NIH LiverTox Likelihood Category A (well-known cause of clinically apparent DILI)
LIVERTOX_CATEGORY_A = {
    "acetaminophen",
    "amiodarone",
    "amoxicillin-clavulanate",
    "atorvastatin",
    "azathioprine",
    "carbamazepine",
    "diclofenac",
    "isoniazid",
    "methotrexate",
    "nitrofurantoin",
    "phenytoin",
    "propylthiouracil",
    "pyrazinamide",
    "rifampicin",
    "sulfamethoxazole-trimethoprim",
    "valproate",
}

# NIH LiverTox Likelihood Category B (highly likely / known cause of DILI)
LIVERTOX_CATEGORY_B = {
    "allopurinol",
    "ceftriaxone",
    "ciprofloxacin",
    "fluconazole",
    "ibuprofen",
    "itraconazole",
    "levofloxacin",
    "losartan",
    "naproxen",
    "sertraline",
    "voriconazole",
}

DIRECT_NEPHROTOXINS = {
    "acyclovir",
    "amikacin",
    "amphotericin-b",
    "cisplatin",
    "colistin",
    "cyclosporine",
    "gentamicin",
    "piperacillin-tazobactam",
    "polymyxin-b",
    "radiocontrast",
    "sulfamethoxazole-trimethoprim",
    "tacrolimus",
    "tenofovir",
    "tobramycin",
    "vancomycin",
}

NSAIDS = {"celecoxib", "diclofenac", "ibuprofen", "indomethacin", "ketorolac", "meloxicam", "naproxen"}
RAAS_BLOCKERS = {
    "candesartan",
    "captopril",
    "enalapril",
    "irbesartan",
    "lisinopril",
    "losartan",
    "olmesartan",
    "perindopril",
    "ramipril",
    "telmisartan",
    "valsartan",
}
DIURETICS = {
    "bumetanide",
    "chlorthalidone",
    "furosemide",
    "hydrochlorothiazide",
    "indapamide",
    "spironolactone",
    "torsemide",
}
AMINOGLYCOSIDES = {"amikacin", "gentamicin", "tobramycin"}
ANTI_TB_HEPATOTOXINS = {"isoniazid", "pyrazinamide", "rifampicin"}

SYNONYMS = {
    "paracetamol": "acetaminophen",
    "apap": "acetaminophen",
    "co-amoxiclav": "amoxicillin-clavulanate",
    "augmentin": "amoxicillin-clavulanate",
    "tmp-smx": "sulfamethoxazole-trimethoprim",
    "co-trimoxazole": "sulfamethoxazole-trimethoprim",
    "bactrim": "sulfamethoxazole-trimethoprim",
    "pip-tazo": "piperacillin-tazobactam",
    "zosyn": "piperacillin-tazobactam",
    "tazocin": "piperacillin-tazobactam",
    "rifampin": "rifampicin",
    "valproic-acid": "valproate",
    "hctz": "hydrochlorothiazide",
    "amphotericin b": "amphotericin-b",
}


@dataclass(frozen=True)
class MedicationBurdenResult:
    """Summary of hepatotoxic/nephrotoxic drug counts and high-risk interaction flags."""

    normalized_medications: List[str]
    livertox_cat_a_agents: List[str]
    livertox_cat_b_agents: List[str]
    hepatotoxin_count: int
    nephrotoxic_agents: List[str]
    nephrotoxin_count: int
    interaction_flags: List[str]

    def to_dict(self) -> dict:
        return asdict(self)


def normalize_drug_name(name: str) -> str:
    cleaned = "-".join(name.strip().lower().replace("_", " ").split())
    return SYNONYMS.get(cleaned, SYNONYMS.get(name.strip().lower(), cleaned))


def assess_regimen_burden(medications: Iterable[str]) -> MedicationBurdenResult:
    """Evaluate concomitant hepatotoxic and nephrotoxic burden and synergistic combinations."""
    normalized = sorted({normalize_drug_name(m) for m in medications if m and m.strip()})
    med_set = set(normalized)

    cat_a = sorted(med_set & LIVERTOX_CATEGORY_A)
    cat_b = sorted(med_set & LIVERTOX_CATEGORY_B)
    hepatotoxins = sorted(set(cat_a) | set(cat_b))

    all_nephro_pool = DIRECT_NEPHROTOXINS | NSAIDS | RAAS_BLOCKERS | DIURETICS
    nephrotoxins = sorted(med_set & all_nephro_pool)

    flags: List[str] = []

    has_nsaid = bool(med_set & NSAIDS)
    has_raas = bool(med_set & RAAS_BLOCKERS)
    has_diuretic = bool(med_set & DIURETICS)

    if has_nsaid and has_raas and has_diuretic:
        flags.append("TRIPLE_WHAMMY_AKI_RISK (NSAID + RAAS blocker + diuretic; Lapi et al., BMJ 2013)")
    elif has_nsaid and (has_raas or has_diuretic):
        flags.append("DUAL_HEMODYNAMIC_NEPHROTOXIC_PAIR (NSAID + RAAS blocker or diuretic)")

    if "vancomycin" in med_set and "piperacillin-tazobactam" in med_set:
        flags.append(
            "VANCOMYCIN_PIPTAZO_COMBINATION (SCr-defined AKI risk vs OAT1/OAT3 pseudonephrotoxicity; "
            "Luther et al., 2018; Miano et al., 2022 - consider cystatin C confirmation)"
        )
    if "vancomycin" in med_set and (med_set & AMINOGLYCOSIDES):
        flags.append("VANCOMYCIN_AMINOGLYCOSIDE_SYNERGISTIC_NEPHROTOXICITY")

    if len(med_set & ANTI_TB_HEPATOTOXINS) >= 2:
        flags.append("COMBINED_ANTITUBERCULOSIS_HEPATOTOXICITY_RISK (Tostmann et al., 2008)")

    if len(hepatotoxins) >= 2:
        flags.append(f"MULTI_HEPATOTOXIN_REGIMEN ({len(hepatotoxins)} LiverTox Cat A/B agents)")
    if len(nephrotoxins) >= 2:
        flags.append(f"MULTI_NEPHROTOXIN_REGIMEN ({len(nephrotoxins)} nephrotoxic/hemodynamic agents)")

    return MedicationBurdenResult(
        normalized_medications=normalized,
        livertox_cat_a_agents=cat_a,
        livertox_cat_b_agents=cat_b,
        hepatotoxin_count=len(hepatotoxins),
        nephrotoxic_agents=nephrotoxins,
        nephrotoxin_count=len(nephrotoxins),
        interaction_flags=flags,
    )
