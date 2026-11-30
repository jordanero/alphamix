#!/usr/bin/env python3
"""Greedily match EAS target traits to EUR traits by N*h2 with EUR rg pruning."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from statistics import median


REPO_DIR = Path(__file__).resolve().parents[4]
SUMSTATS_ROOT = Path("/n/groups/price/ldsc/sumstats_formatted_2024")

DEFAULT_METADATA = SUMSTATS_ROOT / "summary_statistics_2024.txt"
DEFAULT_EUR_H2 = SUMSTATS_ROOT / "sldsc_heritabilities_EUR_2024.txt"
DEFAULT_EUR_RG = SUMSTATS_ROOT / "ldsc_genetic_correlations_trait_pairs_EUR_2024.txt"
DEFAULT_SUMSTATS_DIR = SUMSTATS_ROOT / "sumstats"
DEFAULT_INITIAL_EAS = REPO_DIR / "data/sumstats/jordans_trait_list_eas.txt"
DEFAULT_OUT_DIR = REPO_DIR / "data/reviews/nature-communications/eur_nh2_matched"
DEFAULT_EUR_SLDSC_RESULTS_DIR = REPO_DIR / "data/real_traits_2/baselineLD2.2_plus_maf_grid"


def normalize_row(row: dict[str, str]) -> dict[str, str]:
    return {key.lower().replace(" ", "_"): value for key, value in row.items()}


def parse_float(value: str) -> float:
    if value is None or value.lower() in {"", "nan", "na"}:
        return math.nan
    return float(value)


def read_metadata(path: Path) -> dict[str, dict[str, str]]:
    trait_to_metadata = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for raw_row in reader:
            row = normalize_row(raw_row)
            trait = row["trait_identifier"]
            if trait in trait_to_metadata:
                raise ValueError(f"Duplicate metadata row for {trait}")
            trait_to_metadata[trait] = row
    return trait_to_metadata


def read_h2(path: Path) -> dict[str, dict[str, object]]:
    trait_to_h2 = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            trait = row["trait_identifier"]
            if trait in trait_to_h2:
                raise ValueError(f"Duplicate h2 row for {trait}")
            h2 = parse_float(row["h2"])
            h2_se = parse_float(row["h2_se"])
            h2_z = parse_float(row["h2_z"])
            intercept = parse_float(row["intercept"])
            trait_to_h2[trait] = {
                "h2": h2,
                "h2_se": h2_se,
                "h2_z": h2_z,
                "intercept": intercept,
                "h2_raw": row["h2"],
                "h2_se_raw": row["h2_se"],
                "h2_z_raw": row["h2_z"],
                "intercept_raw": row["intercept"],
            }
    return trait_to_h2


def read_valid_rg(path: Path) -> tuple[set[str], dict[tuple[str, str], float]]:
    traits_with_rg: set[str] = set()
    traits_with_nan_rg: set[str] = set()
    rows: list[tuple[str, str, str]] = []

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            trait1 = row["trait1"]
            trait2 = row["trait2"]
            rg_raw = row["genetic_correlation"]
            traits_with_rg.update([trait1, trait2])
            rows.append((trait1, trait2, rg_raw))
            if rg_raw == "nan":
                traits_with_nan_rg.update([trait1, trait2])

    valid_traits = traits_with_rg - traits_with_nan_rg
    pair_to_rg = {}
    for trait1, trait2, rg_raw in rows:
        if trait1 not in valid_traits or trait2 not in valid_traits:
            continue
        key1 = (trait1, trait2)
        key2 = (trait2, trait1)
        if key1 in pair_to_rg or key2 in pair_to_rg:
            raise ValueError(f"Duplicate rg pair: {trait1}, {trait2}")
        rg = parse_float(rg_raw)
        if math.isnan(rg):
            raise ValueError(f"Unexpected nan rg among valid traits: {trait1}, {trait2}")
        pair_to_rg[key1] = rg
        pair_to_rg[key2] = rg

    return valid_traits, pair_to_rg


def find_sumstats_path(sumstats_dir: Path, trait: str) -> Path | None:
    for suffix in (".sumstats", ".sumstats.gz"):
        path = sumstats_dir / f"{trait}{suffix}"
        if path.exists():
            return path
    return None


def sldsc_ready(results_dir: Path, trait: str) -> dict[str, object]:
    prefix = results_dir / trait
    results_path = prefix.with_suffix(".results")
    delete_path = prefix.with_suffix(".delete")
    part_delete_path = prefix.with_suffix(".part_delete")
    return {
        "eur_sldsc_prefix": str(prefix),
        "eur_sldsc_results_exists": results_path.exists(),
        "eur_sldsc_delete_exists": delete_path.exists(),
        "eur_sldsc_part_delete_exists": part_delete_path.exists(),
        "eur_sldsc_ready": results_path.exists() and delete_path.exists() and part_delete_path.exists(),
    }


def build_eur_candidates(
    metadata_path: Path,
    h2_path: Path,
    rg_path: Path,
    sumstats_dir: Path,
    results_dir: Path,
    min_h2_z: float,
    min_nh2: float,
) -> tuple[list[dict[str, object]], dict[tuple[str, str], float], dict[str, int]]:
    metadata = read_metadata(metadata_path)
    h2 = read_h2(h2_path)
    valid_rg_traits, pair_to_rg = read_valid_rg(rg_path)
    counts = {
        "metadata_rows": len(metadata),
        "h2_rows": len(h2),
        "valid_rg_traits": len(valid_rg_traits),
        "missing_h2": 0,
        "missing_metadata": 0,
        "non_eur_population": 0,
        "missing_sumstats": 0,
        "failed_h2_z": 0,
        "failed_nh2": 0,
        "selected_candidates": 0,
    }

    candidates = []
    for trait in sorted(valid_rg_traits):
        if trait not in h2:
            counts["missing_h2"] += 1
            continue
        if trait not in metadata:
            counts["missing_metadata"] += 1
            continue

        meta = metadata[trait]
        if meta.get("population") != "EUR":
            counts["non_eur_population"] += 1
            continue

        sumstats_path = find_sumstats_path(sumstats_dir, trait)
        if sumstats_path is None:
            counts["missing_sumstats"] += 1
            continue

        h2_info = h2[trait]
        n = int(float(meta["n"]))
        nh2 = float(h2_info["h2"]) * n
        if float(h2_info["h2_z"]) <= min_h2_z:
            counts["failed_h2_z"] += 1
            continue
        if nh2 <= min_nh2:
            counts["failed_nh2"] += 1
            continue

        candidate = {
            "eur_trait_id": trait,
            "eur_trait_name": meta.get("trait_name", ""),
            "eur_origin": meta.get("origin", ""),
            "eur_reference": meta.get("reference", ""),
            "eur_n": n,
            "eur_h2": h2_info["h2"],
            "eur_h2_se": h2_info["h2_se"],
            "eur_h2_z": h2_info["h2_z"],
            "eur_intercept": h2_info["intercept"],
            "eur_nh2": nh2,
            "eur_sumstats_path": str(sumstats_path),
        }
        candidate.update(sldsc_ready(results_dir, trait))
        candidates.append(candidate)

    counts["selected_candidates"] = len(candidates)
    validate_candidate_rg(candidates, pair_to_rg)
    return candidates, pair_to_rg, counts


def validate_candidate_rg(candidates: list[dict[str, object]], pair_to_rg: dict[tuple[str, str], float]) -> None:
    trait_ids = [str(candidate["eur_trait_id"]) for candidate in candidates]
    for i, trait1 in enumerate(trait_ids):
        for trait2 in trait_ids[i + 1 :]:
            if (trait1, trait2) not in pair_to_rg:
                raise ValueError(f"Missing EUR rg for candidate pair: {trait1}, {trait2}")


def read_initial_eas_targets(path: Path) -> list[dict[str, object]]:
    targets = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for rank, row in enumerate(reader, start=1):
            n = int(float(row["n"]))
            h2 = parse_float(row["h2"])
            h2_se = parse_float(row["h2_se"])
            h2_z = parse_float(row["h2_z"])
            nh2 = n * h2
            trait = row["trait_identifier"]
            targets.append(
                {
                    "target_rank": rank,
                    "target_trait_id": trait,
                    "target_source": "ALKES_EAS",
                    "target_source_trait": trait,
                    "target_phenotype": trait,
                    "target_category": "INITIAL_ALKES_EAS_SELECTED",
                    "target_n": n,
                    "target_h2": h2,
                    "target_h2_se": h2_se,
                    "target_h2_z": h2_z,
                    "target_nh2": nh2,
                    "target_intercept": parse_float(row["intercept"]),
                }
            )
    return targets


def nh2_match_score(target: dict[str, object], candidate: dict[str, object]) -> tuple[float, float, str]:
    target_nh2 = float(target["target_nh2"])
    eur_nh2 = float(candidate["eur_nh2"])
    abs_diff = abs(eur_nh2 - target_nh2)
    if target_nh2 > 0 and eur_nh2 > 0:
        abs_log_ratio = abs(math.log(eur_nh2 / target_nh2))
    else:
        abs_log_ratio = math.inf
    return abs_diff, abs_log_ratio, str(candidate["eur_trait_id"])


def match_targets(
    target_set: str,
    targets: list[dict[str, object]],
    eur_candidates: list[dict[str, object]],
    pair_to_rg: dict[tuple[str, str], float],
    max_rg2: float,
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    remaining = {str(candidate["eur_trait_id"]): dict(candidate) for candidate in eur_candidates}
    matched = []
    pruning_log = []
    step_summaries = []

    for step, target in enumerate(targets, start=1):
        pool_before = len(remaining)
        if not remaining:
            pruning_log.append(
                {
                    "target_set": target_set,
                    "step": step,
                    "target_trait_id": target["target_trait_id"],
                    "target_nh2": target["target_nh2"],
                    "candidate_eur_trait_id": "",
                    "candidate_eur_nh2": "",
                    "status": "unmatched",
                    "selected_eur_trait_id": "",
                    "selected_eur_rg": "",
                    "selected_eur_rg2": "",
                    "pool_before": pool_before,
                    "pool_after": 0,
                    "reason": "no_remaining_eur_candidates",
                }
            )
            step_summaries.append(
                {
                    "target_set": target_set,
                    "step": step,
                    "target_trait_id": target["target_trait_id"],
                    "selected_eur_trait_id": "",
                    "pool_before": pool_before,
                    "n_dropped_by_rg": 0,
                    "pool_after": 0,
                }
            )
            continue

        best = min(remaining.values(), key=lambda candidate: nh2_match_score(target, candidate))
        selected_id = str(best["eur_trait_id"])
        abs_diff, abs_log_ratio, _ = nh2_match_score(target, best)
        ratio = float(best["eur_nh2"]) / float(target["target_nh2"])

        match_row = dict(target)
        match_row["target_set"] = target_set
        match_row.update(best)
        match_row["abs_nh2_diff"] = abs_diff
        match_row["nh2_ratio_eur_over_target"] = ratio
        match_row["abs_log_nh2_ratio"] = abs_log_ratio
        matched.append(match_row)

        to_remove = {selected_id}
        pruning_log.append(
            {
                "target_set": target_set,
                "step": step,
                "target_trait_id": target["target_trait_id"],
                "target_nh2": target["target_nh2"],
                "candidate_eur_trait_id": selected_id,
                "candidate_eur_nh2": best["eur_nh2"],
                "status": "selected",
                "selected_eur_trait_id": selected_id,
                "selected_eur_rg": "NA",
                "selected_eur_rg2": "NA",
                "pool_before": pool_before,
                "pool_after": "",
                "reason": "closest_abs_nh2",
            }
        )

        n_dropped_by_rg = 0
        for candidate_id, candidate in remaining.items():
            if candidate_id == selected_id:
                continue
            pair = (candidate_id, selected_id)
            if pair not in pair_to_rg:
                raise ValueError(f"Missing EUR rg for selected/candidate pair: {candidate_id}, {selected_id}")
            rg = pair_to_rg[pair]
            rg2 = rg**2
            if rg2 > max_rg2:
                to_remove.add(candidate_id)
                n_dropped_by_rg += 1
                pruning_log.append(
                    {
                        "target_set": target_set,
                        "step": step,
                        "target_trait_id": target["target_trait_id"],
                        "target_nh2": target["target_nh2"],
                        "candidate_eur_trait_id": candidate_id,
                        "candidate_eur_nh2": candidate["eur_nh2"],
                        "status": "dropped",
                        "selected_eur_trait_id": selected_id,
                        "selected_eur_rg": rg,
                        "selected_eur_rg2": rg2,
                        "pool_before": pool_before,
                        "pool_after": "",
                        "reason": "eur_rg2_above_threshold",
                    }
                )

        for candidate_id in to_remove:
            remaining.pop(candidate_id, None)
        pool_after = len(remaining)
        for row in reversed(pruning_log):
            if row["target_set"] != target_set or row["step"] != step:
                break
            row["pool_after"] = pool_after
        step_summaries.append(
            {
                "target_set": target_set,
                "step": step,
                "target_trait_id": target["target_trait_id"],
                "selected_eur_trait_id": selected_id,
                "pool_before": pool_before,
                "n_dropped_by_rg": n_dropped_by_rg,
                "pool_after": pool_after,
            }
        )

    return matched, pruning_log, step_summaries


def selected_pairwise_rg(
    target_set: str,
    matched: list[dict[str, object]],
    pair_to_rg: dict[tuple[str, str], float],
) -> list[dict[str, object]]:
    rows = []
    for i, row1 in enumerate(matched):
        for row2 in matched[i + 1 :]:
            trait1 = str(row1["eur_trait_id"])
            trait2 = str(row2["eur_trait_id"])
            rg = pair_to_rg[(trait1, trait2)]
            rows.append(
                {
                    "target_set": target_set,
                    "eur_trait1": trait1,
                    "eur_trait2": trait2,
                    "rg": rg,
                    "rg2": rg**2,
                }
            )
    return rows


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_eur_trait_list_for_ldsc(path: Path, matched: list[dict[str, object]]) -> None:
    rows = []
    for row in matched:
        rows.append(
            {
                "trait_identifier": row["eur_trait_id"],
                "h2": row["eur_h2"],
                "h2_se": row["eur_h2_se"],
                "h2_z": row["eur_h2_z"],
                "intercept": row["eur_intercept"],
                "n": row["eur_n"],
            }
        )
    write_tsv(path, rows, ["trait_identifier", "h2", "h2_se", "h2_z", "intercept", "n"])


def summarize_match_set(
    target_set: str,
    targets: list[dict[str, object]],
    matched: list[dict[str, object]],
    pairwise_rows: list[dict[str, object]],
    n_eur_candidates: int,
) -> dict[str, object]:
    target_nh2 = [float(row["target_nh2"]) for row in targets]
    eur_nh2 = [float(row["eur_nh2"]) for row in matched]
    ready = [row for row in matched if row["eur_sldsc_ready"]]
    max_rg2 = max([float(row["rg2"]) for row in pairwise_rows], default=0.0)
    return {
        "target_set": target_set,
        "n_targets": len(targets),
        "n_matched": len(matched),
        "n_unmatched": len(targets) - len(matched),
        "n_eur_candidates": n_eur_candidates,
        "sum_target_nh2": sum(target_nh2),
        "sum_eur_nh2": sum(eur_nh2) if eur_nh2 else 0.0,
        "median_target_nh2": median(target_nh2) if target_nh2 else "",
        "median_eur_nh2": median(eur_nh2) if eur_nh2 else "",
        "max_selected_eur_rg2": max_rg2,
        "n_selected_eur_sldsc_ready": len(ready),
        "n_selected_eur_sldsc_missing": len(matched) - len(ready),
    }


def run_for_target_set(
    target_set: str,
    targets: list[dict[str, object]],
    out_dir: Path,
    eur_candidates: list[dict[str, object]],
    pair_to_rg: dict[tuple[str, str], float],
    max_rg2: float,
) -> dict[str, object]:
    matched, pruning_log, step_summaries = match_targets(
        target_set=target_set,
        targets=targets,
        eur_candidates=eur_candidates,
        pair_to_rg=pair_to_rg,
        max_rg2=max_rg2,
    )
    pairwise_rows = selected_pairwise_rg(target_set, matched, pair_to_rg)

    target_dir = out_dir / target_set
    matched_fields = [
        "target_set",
        "target_rank",
        "target_trait_id",
        "target_source",
        "target_source_trait",
        "target_phenotype",
        "target_category",
        "target_n",
        "target_h2",
        "target_h2_se",
        "target_h2_z",
        "target_nh2",
        "target_intercept",
        "eur_trait_id",
        "eur_trait_name",
        "eur_origin",
        "eur_reference",
        "eur_n",
        "eur_h2",
        "eur_h2_se",
        "eur_h2_z",
        "eur_intercept",
        "eur_nh2",
        "abs_nh2_diff",
        "nh2_ratio_eur_over_target",
        "abs_log_nh2_ratio",
        "eur_sumstats_path",
        "eur_sldsc_prefix",
        "eur_sldsc_results_exists",
        "eur_sldsc_delete_exists",
        "eur_sldsc_part_delete_exists",
        "eur_sldsc_ready",
    ]
    pruning_fields = [
        "target_set",
        "step",
        "target_trait_id",
        "target_nh2",
        "candidate_eur_trait_id",
        "candidate_eur_nh2",
        "status",
        "selected_eur_trait_id",
        "selected_eur_rg",
        "selected_eur_rg2",
        "pool_before",
        "pool_after",
        "reason",
    ]
    step_fields = [
        "target_set",
        "step",
        "target_trait_id",
        "selected_eur_trait_id",
        "pool_before",
        "n_dropped_by_rg",
        "pool_after",
    ]
    pairwise_fields = ["target_set", "eur_trait1", "eur_trait2", "rg", "rg2"]

    write_tsv(target_dir / "matched_traits.tsv", matched, matched_fields)
    write_eur_trait_list_for_ldsc(target_dir / "eur_trait_list_for_ldsc.tsv", matched)
    write_tsv(target_dir / "pruning_log.tsv", pruning_log, pruning_fields)
    write_tsv(target_dir / "selection_steps.tsv", step_summaries, step_fields)
    write_tsv(target_dir / "selected_pairwise_rg.tsv", pairwise_rows, pairwise_fields)
    return summarize_match_set(target_set, targets, matched, pairwise_rows, len(eur_candidates))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", type=Path, default=DEFAULT_METADATA)
    parser.add_argument("--eur-h2", type=Path, default=DEFAULT_EUR_H2)
    parser.add_argument("--eur-rg", type=Path, default=DEFAULT_EUR_RG)
    parser.add_argument("--sumstats-dir", type=Path, default=DEFAULT_SUMSTATS_DIR)
    parser.add_argument("--initial-eas", type=Path, default=DEFAULT_INITIAL_EAS)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--eur-sldsc-results-dir", type=Path, default=DEFAULT_EUR_SLDSC_RESULTS_DIR)
    parser.add_argument("--min-h2-z", type=float, default=6.0)
    parser.add_argument("--min-nh2", type=float, default=10000.0)
    parser.add_argument("--max-rg2", type=float, default=0.1)
    args = parser.parse_args()

    eur_candidates, pair_to_rg, candidate_counts = build_eur_candidates(
        metadata_path=args.metadata,
        h2_path=args.eur_h2,
        rg_path=args.eur_rg,
        sumstats_dir=args.sumstats_dir,
        results_dir=args.eur_sldsc_results_dir,
        min_h2_z=args.min_h2_z,
        min_nh2=args.min_nh2,
    )
    args.out_dir.mkdir(parents=True, exist_ok=True)

    candidate_fields = [
        "eur_trait_id",
        "eur_trait_name",
        "eur_origin",
        "eur_reference",
        "eur_n",
        "eur_h2",
        "eur_h2_se",
        "eur_h2_z",
        "eur_intercept",
        "eur_nh2",
        "eur_sumstats_path",
        "eur_sldsc_prefix",
        "eur_sldsc_results_exists",
        "eur_sldsc_delete_exists",
        "eur_sldsc_part_delete_exists",
        "eur_sldsc_ready",
    ]
    write_tsv(args.out_dir / "eur_candidate_traits.tsv", eur_candidates, candidate_fields)
    write_tsv(
        args.out_dir / "eur_candidate_filter_counts.tsv",
        [{"filter": key, "count": value} for key, value in candidate_counts.items()],
        ["filter", "count"],
    )

    target_sets = [
        ("alkes_eas_8", read_initial_eas_targets(args.initial_eas)),
    ]

    summaries = []
    for target_set, targets in target_sets:
        summaries.append(
            run_for_target_set(
                target_set=target_set,
                targets=targets,
                out_dir=args.out_dir,
                eur_candidates=eur_candidates,
                pair_to_rg=pair_to_rg,
                max_rg2=args.max_rg2,
            )
        )

    summary_fields = [
        "target_set",
        "n_targets",
        "n_matched",
        "n_unmatched",
        "n_eur_candidates",
        "sum_target_nh2",
        "sum_eur_nh2",
        "median_target_nh2",
        "median_eur_nh2",
        "max_selected_eur_rg2",
        "n_selected_eur_sldsc_ready",
        "n_selected_eur_sldsc_missing",
    ]
    write_tsv(args.out_dir / "summary.tsv", summaries, summary_fields)

    print(f"Wrote EUR candidate table and matched sets under {args.out_dir}")
    for summary in summaries:
        print(
            "{target_set}: matched {n_matched}/{n_targets}; "
            "sum target N*h2={sum_target_nh2:.3f}; sum EUR N*h2={sum_eur_nh2:.3f}; "
            "ready EUR S-LDSC={n_selected_eur_sldsc_ready}/{n_matched}".format(**summary)
        )


if __name__ == "__main__":
    main()
