#!/usr/bin/env python3
"""Create a nonredundant trait list from LDSC h2 and rg summary files."""

import argparse
import csv
import sys
from pathlib import Path


def normalized_row(row):
    return {key.lower().replace(" ", "_"): value for key, value in row.items()}


def read_metadata_n(metadata_path):
    trait_to_n = {}
    with open(metadata_path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for raw_row in reader:
            row = normalized_row(raw_row)
            trait = row["trait_identifier"]
            if not trait:
                continue
            trait_to_n[trait] = int(float(row["n"]))
    return trait_to_n


def read_valid_traits_and_rg(rg_path):
    traits_with_rg = set()
    traits_with_nan_rg = set()
    pair_to_rg2 = {}

    with open(rg_path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            trait1 = row["trait1"]
            trait2 = row["trait2"]
            rg = row["genetic_correlation"]

            traits_with_rg.update([trait1, trait2])
            if rg == "nan":
                traits_with_nan_rg.update([trait1, trait2])
                continue

            key1 = (trait1, trait2)
            key2 = (trait2, trait1)
            if key1 in pair_to_rg2 or key2 in pair_to_rg2:
                raise ValueError(f"Duplicate rg pair: {trait1}, {trait2}")

            pair_to_rg2[key1] = float(rg) ** 2
            pair_to_rg2[key2] = float(rg) ** 2

    return traits_with_rg - traits_with_nan_rg, pair_to_rg2


def read_h2_info(h2_path):
    trait_to_h2 = {}
    with open(h2_path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            trait = row["trait_identifier"]
            if trait in trait_to_h2:
                raise ValueError(f"Duplicate h2 row: {trait}")
            trait_to_h2[trait] = {
                "h2": float(row["h2"]),
                "h2_raw": row["h2"],
                "h2_se_raw": row["h2_se"],
                "h2_z": float(row["h2_z"]),
                "h2_z_raw": row["h2_z"],
                "intercept_raw": row["intercept"],
            }
    return trait_to_h2


def select_traits(valid_traits, pair_to_rg2, trait_to_h2, trait_to_n, min_h2_z, min_nh2, max_rg2):
    candidates = []
    missing_h2 = []
    missing_n = []

    for trait in sorted(valid_traits):
        if trait not in trait_to_h2:
            missing_h2.append(trait)
            continue
        if trait not in trait_to_n:
            missing_n.append(trait)
            continue

        h2_info = trait_to_h2[trait]
        n = trait_to_n[trait]
        nh2 = h2_info["h2"] * n
        if h2_info["h2_z"] > min_h2_z and nh2 > min_nh2:
            candidates.append(
                {
                    "trait": trait,
                    "h2_info": h2_info,
                    "n": n,
                    "nh2": nh2,
                }
            )

    if missing_h2:
        print(f"Warning: {len(missing_h2)} rg-valid traits missing h2 rows", file=sys.stderr)
    if missing_n:
        print(f"Warning: {len(missing_n)} rg-valid traits missing metadata N", file=sys.stderr)

    selected = []
    while candidates:
        candidates.sort(key=lambda item: (-item["nh2"], item["trait"]))
        best = candidates[0]
        selected.append(best)

        next_candidates = []
        for candidate in candidates[1:]:
            pair = (candidate["trait"], best["trait"])
            if pair not in pair_to_rg2:
                raise ValueError(f"Missing rg for selected candidate pair: {pair[0]}, {pair[1]}")
            if pair_to_rg2[pair] <= max_rg2:
                next_candidates.append(candidate)
        candidates = next_candidates

    return selected


def write_trait_list(selected, out_path):
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with open(out_path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["trait_identifier", "h2", "h2_se", "h2_z", "intercept", "n"])
        for item in selected:
            h2_info = item["h2_info"]
            writer.writerow(
                [
                    item["trait"],
                    h2_info["h2_raw"],
                    h2_info["h2_se_raw"],
                    h2_info["h2_z_raw"],
                    h2_info["intercept_raw"],
                    item["n"],
                ]
            )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata", required=True, help="summary_statistics_2024.txt-style metadata")
    parser.add_argument("--h2", required=True, help="sldsc_heritabilities_*_2024.txt")
    parser.add_argument("--rg", required=True, help="ldsc_genetic_correlations_trait_pairs_*_2024.txt")
    parser.add_argument("--out", required=True, help="Output nonredundant trait list")
    parser.add_argument("--min-h2-z", type=float, default=6.0)
    parser.add_argument("--min-nh2", type=float, default=2e4)
    parser.add_argument("--max-rg2", type=float, default=0.1)
    args = parser.parse_args()

    trait_to_n = read_metadata_n(args.metadata)
    valid_traits, pair_to_rg2 = read_valid_traits_and_rg(args.rg)
    trait_to_h2 = read_h2_info(args.h2)
    selected = select_traits(
        valid_traits=valid_traits,
        pair_to_rg2=pair_to_rg2,
        trait_to_h2=trait_to_h2,
        trait_to_n=trait_to_n,
        min_h2_z=args.min_h2_z,
        min_nh2=args.min_nh2,
        max_rg2=args.max_rg2,
    )
    write_trait_list(selected, args.out)

    print(f"Wrote {len(selected)} traits to {args.out}")


if __name__ == "__main__":
    main()
