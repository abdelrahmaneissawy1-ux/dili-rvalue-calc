"""Command-line interface for single-patient and batch CSV cohort DILI/DIKI analysis."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from .burden import assess_regimen_burden
from .hepatotoxicity import evaluate_dili
from .nephrotoxicity import calculate_renal_function, evaluate_diki


def _opt_float(val: Optional[str]) -> Optional[float]:
    if val is None or str(val).strip() == "":
        return None
    return float(str(val).strip())


def _opt_bool(val: Optional[str], default: bool = True) -> bool:
    if val is None or str(val).strip() == "":
        return default
    return str(val).strip().lower() in {"1", "true", "yes", "y"}


def _split_meds(raw: Optional[str]) -> List[str]:
    if not raw:
        return []
    normalized_sep = raw.replace(";", ",")
    return [item.strip() for item in normalized_sep.split(",") if item.strip()]


def _run_single(args: argparse.Namespace) -> int:
    payload: Dict[str, Any] = {}

    if args.alt is not None or args.alp is not None:
        if args.alt is None or args.alt_uln is None or args.alp is None or args.alp_uln is None:
            raise ValueError("Single DILI calculation requires --alt, --alt-uln, --alp, and --alp-uln.")
        dili = evaluate_dili(
            alt=args.alt,
            alt_uln=args.alt_uln,
            alp=args.alp,
            alp_uln=args.alp_uln,
            ast=args.ast,
            ast_uln=args.ast_uln,
            tbl=args.tbl,
            tbl_uln=args.tbl_uln,
        )
        payload["dili"] = dili.to_dict()

    if args.scr_current is not None and args.scr_baseline is not None:
        diki = evaluate_diki(
            scr_current=args.scr_current,
            scr_baseline=args.scr_baseline,
            within_48h=not args.over_48h,
            on_rrt=args.on_rrt,
        )
        payload["diki"] = diki.to_dict()

    if args.scr_current is not None and args.age is not None and args.sex is not None:
        renal = calculate_renal_function(
            scr_mg_dl=args.scr_current,
            age_years=args.age,
            sex=args.sex,
            weight_kg=args.weight_kg,
            height_cm=args.height_cm,
        )
        payload["renal_function"] = renal.to_dict()

    if args.meds:
        burden = assess_regimen_burden(_split_meds(args.meds))
        payload["regimen_burden"] = burden.to_dict()

    print(json.dumps(payload, indent=2))
    return 0


def process_cohort_csv(
    input_csv: Path,
    output_csv: Path,
    summary_json: Optional[Path] = None,
) -> Dict[str, Any]:
    """Process an inpatient CSV cohort and write DILI, DIKI, and regimen burden metrics."""
    rows_out: List[Dict[str, Any]] = []

    counts = {
        "total_patients": 0,
        "meets_easl_dili_threshold": 0,
        "dili_patterns_among_threshold_cases": {"Hepatocellular": 0, "Mixed": 0, "Cholestatic": 0},
        "fda_hys_law_cases": 0,
        "robles_diaz_nr_hys_law_cases": 0,
        "kdigo_aki_any": 0,
        "kdigo_stage_counts": {"0": 0, "1": 0, "2": 0, "3": 0},
        "combined_dili_and_diki_cases": 0,
        "triple_whammy_regimens": 0,
    }

    with input_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            counts["total_patients"] += 1
            out: Dict[str, Any] = dict(row)

            alt = _opt_float(row.get("alt"))
            alt_uln = _opt_float(row.get("alt_uln"))
            alp = _opt_float(row.get("alp"))
            alp_uln = _opt_float(row.get("alp_uln"))
            ast = _opt_float(row.get("ast"))
            ast_uln = _opt_float(row.get("ast_uln"))
            tbl = _opt_float(row.get("tbl"))
            tbl_uln = _opt_float(row.get("tbl_uln"))

            dili_positive = False
            if alt is not None and alt_uln is not None and alp is not None and alp_uln is not None:
                dili = evaluate_dili(
                    alt=alt,
                    alt_uln=alt_uln,
                    alp=alp,
                    alp_uln=alp_uln,
                    ast=ast,
                    ast_uln=ast_uln,
                    tbl=tbl,
                    tbl_uln=tbl_uln,
                )
                out["r_value"] = dili.r_value
                out["dili_pattern"] = dili.pattern
                out["nr_value"] = dili.nr_value if dili.nr_value is not None else ""
                out["nr_pattern"] = dili.nr_pattern if dili.nr_pattern is not None else ""
                out["meets_easl_dili_threshold"] = dili.meets_easl_dili_threshold
                out["fda_hys_law"] = dili.fda_hys_law_biochemical
                out["robles_diaz_nr_hys_law"] = dili.robles_diaz_nr_hys_law

                dili_positive = dili.meets_easl_dili_threshold
                if dili_positive:
                    counts["meets_easl_dili_threshold"] += 1
                    counts["dili_patterns_among_threshold_cases"][dili.pattern] += 1
                if dili.fda_hys_law_biochemical:
                    counts["fda_hys_law_cases"] += 1
                if dili.robles_diaz_nr_hys_law:
                    counts["robles_diaz_nr_hys_law_cases"] += 1
            else:
                out.update(
                    {
                        "r_value": "",
                        "dili_pattern": "",
                        "nr_value": "",
                        "nr_pattern": "",
                        "meets_easl_dili_threshold": "",
                        "fda_hys_law": "",
                        "robles_diaz_nr_hys_law": "",
                    }
                )

            scr_cur = _opt_float(row.get("scr_current"))
            scr_base = _opt_float(row.get("scr_baseline"))
            within_48h = _opt_bool(row.get("within_48h"), default=True)
            on_rrt = _opt_bool(row.get("on_rrt"), default=False)

            diki_positive = False
            if scr_cur is not None and scr_base is not None:
                diki = evaluate_diki(
                    scr_current=scr_cur,
                    scr_baseline=scr_base,
                    within_48h=within_48h,
                    on_rrt=on_rrt,
                )
                out["scr_ratio"] = diki.scr_ratio
                out["kdigo_aki_stage"] = diki.kdigo_aki_stage
                out["aki_detected"] = diki.aki_detected
                counts["kdigo_stage_counts"][str(diki.kdigo_aki_stage)] += 1
                if diki.aki_detected:
                    diki_positive = True
                    counts["kdigo_aki_any"] += 1
            else:
                out.update({"scr_ratio": "", "kdigo_aki_stage": "", "aki_detected": ""})

            if dili_positive and diki_positive:
                counts["combined_dili_and_diki_cases"] += 1

            age = _opt_float(row.get("age"))
            sex = row.get("sex")
            weight_kg = _opt_float(row.get("weight_kg"))
            height_cm = _opt_float(row.get("height_cm"))
            if scr_cur is not None and age is not None and sex and sex.strip():
                renal = calculate_renal_function(
                    scr_mg_dl=scr_cur,
                    age_years=age,
                    sex=sex,
                    weight_kg=weight_kg,
                    height_cm=height_cm,
                )
                out["ckd_epi_2021_egfr"] = renal.ckd_epi_2021_egfr
                out["cockcroft_gault_crcl"] = (
                    renal.cockcroft_gault_crcl_ml_min if renal.cockcroft_gault_crcl_ml_min is not None else ""
                )
                out["deindexed_ckd_epi_ml_min"] = (
                    renal.deindexed_ckd_epi_ml_min if renal.deindexed_ckd_epi_ml_min is not None else ""
                )
            else:
                out.update(
                    {
                        "ckd_epi_2021_egfr": "",
                        "cockcroft_gault_crcl": "",
                        "deindexed_ckd_epi_ml_min": "",
                    }
                )

            burden = assess_regimen_burden(_split_meds(row.get("medications")))
            out["hepatotoxin_count"] = burden.hepatotoxin_count
            out["nephrotoxin_count"] = burden.nephrotoxin_count
            out["interaction_flags"] = " | ".join(burden.interaction_flags)
            if any("TRIPLE_WHAMMY" in f for f in burden.interaction_flags):
                counts["triple_whammy_regimens"] += 1

            rows_out.append(out)

    if rows_out:
        output_csv.parent.mkdir(parents=True, exist_ok=True)
        with output_csv.open("w", encoding="utf-8", newline="") as fh_out:
            writer = csv.DictWriter(fh_out, fieldnames=list(rows_out[0].keys()))
            writer.writeheader()
            writer.writerows(rows_out)

    if summary_json is not None:
        summary_json.parent.mkdir(parents=True, exist_ok=True)
        summary_json.write_text(json.dumps(counts, indent=2) + "\n", encoding="utf-8")

    return counts


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="dili-calc",
        description="Classify DILI (R-value, nR, Hy's Law), KDIGO DIKI/AKI stage, eGFR/CrCl, and regimen burden.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    single = sub.add_parser("single", help="Evaluate a single patient from command-line lab values.")
    single.add_argument("--alt", type=float, help="Measured ALT (U/L)")
    single.add_argument("--alt-uln", type=float, help="ALT upper limit of normal (U/L)")
    single.add_argument("--alp", type=float, help="Measured ALP (U/L)")
    single.add_argument("--alp-uln", type=float, help="ALP upper limit of normal (U/L)")
    single.add_argument("--ast", type=float, help="Optional measured AST (U/L)")
    single.add_argument("--ast-uln", type=float, help="Optional AST upper limit of normal (U/L)")
    single.add_argument("--tbl", type=float, help="Optional total bilirubin")
    single.add_argument("--tbl-uln", type=float, help="Optional total bilirubin ULN")
    single.add_argument("--scr-current", type=float, help="Current serum creatinine (mg/dL)")
    single.add_argument("--scr-baseline", type=float, help="Baseline serum creatinine (mg/dL)")
    single.add_argument("--over-48h", action="store_true", help="Indicate SCr rise occurred over >48h (up to 7 days)")
    single.add_argument("--on-rrt", action="store_true", help="Patient initiated renal replacement therapy")
    single.add_argument("--age", type=float, help="Adult age in years (>= 18)")
    single.add_argument("--sex", type=str, help="Sex ('M' or 'F')")
    single.add_argument("--weight-kg", type=float, help="Total body weight (kg)")
    single.add_argument("--height-cm", type=float, help="Height (cm)")
    single.add_argument("--meds", type=str, help="Comma- or semicolon-separated medication list")

    cohort = sub.add_parser("cohort", help="Batch-evaluate an inpatient CSV table.")
    cohort.add_argument("input_csv", type=Path, help="Input CSV file path")
    cohort.add_argument("-o", "--output", type=Path, required=True, help="Output annotated CSV path")
    cohort.add_argument("--summary", type=Path, help="Optional path to write cohort summary JSON")

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "single":
            return _run_single(args)
        if args.command == "cohort":
            counts = process_cohort_csv(args.input_csv, args.output, args.summary)
            print(json.dumps(counts, indent=2))
            return 0
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
