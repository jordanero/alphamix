#!/usr/bin/env python3
"""Fit the joint EUR alpha_mix model for the chi-square-50 sensitivity."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd


REPO_DIR = Path("/n/groups/price/jordan/h2xancestry")
SCRIPTS_DIR = REPO_DIR / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.append(str(SCRIPTS_DIR))

DEFAULT_TRAIT_LIST = REPO_DIR / "data/sumstats/jordans_trait_list.txt"
DEFAULT_RESULTS_DIR = (
    REPO_DIR
    / "data/reviews/nature-communications/infinitesimal-effects/chisq-max-50/"
    "sldsc/baselineLD2.2_plus_maf_grid"
)
DEFAULT_OUT_DIR = (
    REPO_DIR
    / "data/reviews/nature-communications/infinitesimal-effects/chisq-max-50/"
    "alpha_mix/baselineLD2.2_plus_maf_grid"
)
DEFAULT_GRID_PREFIX = (
    REPO_DIR / "data/ldscores/1000G_EUR_Phase3/maf_grid/maf_grid"
)
DEFAULT_BASELINE_PREFIX = (
    REPO_DIR
    / "data/ldscores/1000G_EUR_Phase3/baselineLD2.2_no_maf_bins/"
    "baselineLD_no_maf_bins"
)
DEFAULT_EUR_MAF_PREFIX = Path(
    "/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/"
    "1000G.EUR.QC"
)
DEFAULT_AFR_MAF_PREFIX = (
    REPO_DIR / "data/af/1000G_EUR_Phase3/1000G.EUR.QC"
)
REQUIRED_LDSC_SUFFIXES = ("log", "results", "delete", "part_delete", "blocks")
FILTER_RE = re.compile(
    r"Removed (?P<removed>\d+) SNPs with chi\^2 > (?P<cutoff>[0-9.eE+-]+) "
    r"\((?P<retained>\d+) SNPs remain\)"
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trait-list", type=Path, default=DEFAULT_TRAIT_LIST)
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--grid-annotation-prefix", type=Path, default=DEFAULT_GRID_PREFIX)
    parser.add_argument(
        "--baseline-annotation-prefix", type=Path, default=DEFAULT_BASELINE_PREFIX
    )
    parser.add_argument("--eur-maf-prefix", type=Path, default=DEFAULT_EUR_MAF_PREFIX)
    parser.add_argument(
        "--african-maf-prefix", type=Path, default=DEFAULT_AFR_MAF_PREFIX
    )
    parser.add_argument("--african-maf-suffix", default="MAF_afr_v2.txt")
    parser.add_argument("--n-chrom", type=int, default=22)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--fit-name", default="joint_w_unconstrained")
    parser.add_argument("--skip-jackknife", action="store_true")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def read_traits(path: Path) -> list[str]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing trait list: {path}")
    traits = pd.read_csv(path, sep="\t").iloc[:, 0].astype(str).tolist()
    if len(traits) != 50:
        raise ValueError(f"Expected 50 traits in {path}; found {len(traits)}.")
    duplicates = sorted(pd.Series(traits)[pd.Series(traits).duplicated()].unique())
    if duplicates:
        raise ValueError(f"Duplicate trait identifiers in {path}: {duplicates}")
    return traits


def expected_outputs(prefix: Path, skip_jackknife: bool) -> list[Path]:
    if skip_jackknife:
        return [Path(f"{prefix}.alpha_mix.skip_jackknife.txt")]
    return [
        Path(f"{prefix}.alpha_mix.txt"),
        Path(f"{prefix}.alpha_mix_varying_w.txt"),
    ]


def validate_inputs(args: argparse.Namespace, traits: list[str]) -> None:
    if args.workers < 1:
        raise ValueError("--workers must be at least 1.")
    missing: list[Path] = []
    for trait in traits:
        for suffix in REQUIRED_LDSC_SUFFIXES:
            path = args.results_dir / f"{trait}.{suffix}"
            if not path.is_file() or path.stat().st_size == 0:
                missing.append(path)

    for chrom in range(1, args.n_chrom + 1):
        required = [
            Path(f"{args.grid_annotation_prefix}.{chrom}.annot.gz"),
            Path(f"{args.baseline_annotation_prefix}.{chrom}.annot.gz"),
            Path(f"{args.eur_maf_prefix}.{chrom}.frq"),
            Path(
                f"{args.african_maf_prefix}.{chrom}.{args.african_maf_suffix}"
            ),
        ]
        missing.extend(path for path in required if not path.is_file())

    if missing:
        preview = "\n".join(str(path) for path in missing[:30])
        extra = "" if len(missing) <= 30 else f"\n... and {len(missing) - 30} more"
        raise FileNotFoundError(f"Missing required inputs:\n{preview}{extra}")

    invalid: list[str] = []
    expected_blocks = set(range(200))
    for trait in traits:
        log_path = args.results_dir / f"{trait}.log"
        log_text = log_path.read_text()
        filter_matches = list(FILTER_RE.finditer(log_text))
        if "Analysis finished at" not in log_text:
            invalid.append(f"{log_path}: S-LDSC did not finish successfully")
        if len(filter_matches) != 1:
            invalid.append(
                f"{log_path}: expected one chi-square filter record, "
                f"found {len(filter_matches)}"
            )
        elif float(filter_matches[0].group("cutoff")) != 50.0:
            invalid.append(
                f"{log_path}: expected chi-square cutoff 50, found "
                f"{filter_matches[0].group('cutoff')}"
            )

        results_path = args.results_dir / f"{trait}.results"
        n_results = len(pd.read_csv(results_path, sep="\t"))
        if n_results != 207:
            invalid.append(f"{results_path}: expected 207 categories, found {n_results}")

        part_delete_path = args.results_dir / f"{trait}.part_delete"
        part_delete_shape = pd.read_csv(
            part_delete_path, sep=r"\s+", header=None
        ).shape
        if part_delete_shape != (200, 207):
            invalid.append(
                f"{part_delete_path}: expected shape (200, 207), found "
                f"{part_delete_shape}"
            )

        blocks_path = args.results_dir / f"{trait}.blocks"
        block_values = pd.read_csv(blocks_path, sep="\t", usecols=["block"])["block"]
        if block_values.isna().any() or not (block_values % 1 == 0).all():
            invalid.append(f"{blocks_path}: non-integer or missing block labels")
        elif set(block_values.astype(int).unique()) != expected_blocks:
            invalid.append(f"{blocks_path}: block labels are not exactly 0-199")

    if invalid:
        preview = "\n".join(invalid[:30])
        extra = "" if len(invalid) <= 30 else f"\n... and {len(invalid) - 30} more"
        raise ValueError(f"Invalid jackknife outputs:\n{preview}{extra}")


def main() -> None:
    args = parse_args()
    traits = read_traits(args.trait_list)
    out_prefix = args.out_dir / args.fit_name

    validate_inputs(args, traits)
    existing = [
        path for path in expected_outputs(out_prefix, args.skip_jackknife) if path.exists()
    ]
    if existing and not args.check_only and not args.force:
        joined = "\n".join(str(path) for path in existing)
        raise FileExistsError(f"Output exists. Use --force to overwrite:\n{joined}")

    print(f"Traits: {len(traits)} from {args.trait_list}")
    print(f"S-LDSC results: {args.results_dir}")
    print(f"Output prefix: {out_prefix}")
    print("Model: joint alpha_mix with point-estimate w allowed outside [0, 1]")
    print(f"Skip jackknife: {args.skip_jackknife}")
    if args.check_only:
        print("Check-only validation passed.")
        return

    import ldsc_utils

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ldsc_utils.get_alpha_from_grid_across_traits_pmix_thresholded(
        results_dir=str(args.results_dir),
        traits=traits,
        in_sample_annotation_prefix_list=[
            str(args.grid_annotation_prefix),
            str(args.baseline_annotation_prefix),
        ],
        grid_annotation_prefix=str(args.grid_annotation_prefix),
        out_path_prefix=str(out_prefix),
        european_maf_prefix=str(args.eur_maf_prefix),
        african_maf_prefix=str(args.african_maf_prefix),
        african_maf_suffix=args.african_maf_suffix,
        n_chrom=args.n_chrom,
        allow_w_out_of_range=True,
        pmix_threshold=None,
        workers=args.workers,
        skip_jackknife=args.skip_jackknife,
    )


if __name__ == "__main__":
    main()
