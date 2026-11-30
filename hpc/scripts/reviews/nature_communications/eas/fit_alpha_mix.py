#!/usr/bin/env python3
"""Fit alpha_mix models for the Nature Communications EAS review analysis."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd


REPO_DIR = Path("/n/groups/price/jordan/h2xancestry")
SCRIPTS_DIR = REPO_DIR / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.append(str(SCRIPTS_DIR))


DEFAULT_TRAIT_LIST = REPO_DIR / "data/sumstats/jordans_trait_list_eas.txt"
DEFAULT_RESULTS_DIR = (
    REPO_DIR
    / "data/reviews/nature-communications/eas/sldsc/baselineLD2.2_plus_maf_grid"
)
DEFAULT_OUT_DIR = (
    REPO_DIR
    / "data/reviews/nature-communications/eas/alpha_mix/baselineLD2.2_plus_maf_grid"
)
DEFAULT_GRID_PREFIX = (
    REPO_DIR / "data/reviews/nature-communications/eas/ldscores/maf_grid/maf_grid"
)
DEFAULT_BASELINE_PREFIX = (
    REPO_DIR
    / "data/reviews/nature-communications/eas/ldscores/"
    "baselineLD2.2_no_maf_bins/baselineLD_no_maf_bins"
)
DEFAULT_EAS_MAF_PREFIX = Path(
    "/n/groups/price/ldsc/reference_files/1000G_EAS_Phase3/plink_files/1000G.EAS.QC"
)
DEFAULT_AFR_MAF_PREFIX = (
    REPO_DIR / "data/reviews/nature-communications/eas/af/1000G.EAS.QC"
)
REQUIRED_LDSC_SUFFIXES = ("log", "results", "part_delete", "blocks")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mode",
        choices=("joint", "trait-specific"),
        default="joint",
        help="Fit all selected EAS traits jointly or one trait by index.",
    )
    parser.add_argument(
        "--trait-list",
        type=Path,
        default=DEFAULT_TRAIT_LIST,
        help="Tab-delimited trait list with trait identifiers in the first column.",
    )
    parser.add_argument(
        "--trait",
        action="append",
        help="Trait identifier to include. May be supplied multiple times.",
    )
    parser.add_argument(
        "--trait-index",
        type=int,
        help="1-based row index in --trait-list, excluding the header.",
    )
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--grid-annotation-prefix", type=Path, default=DEFAULT_GRID_PREFIX)
    parser.add_argument(
        "--baseline-annotation-prefix", type=Path, default=DEFAULT_BASELINE_PREFIX
    )
    parser.add_argument(
        "--in-sample-annotation-prefix",
        type=Path,
        action="append",
        help=(
            "Annotation prefix used in the S-LDSC fit, without .{chrom}.annot.gz. "
            "May be supplied multiple times. Defaults to grid plus baseline-no-MAF."
        ),
    )
    parser.add_argument(
        "--eas-maf-prefix",
        type=Path,
        default=DEFAULT_EAS_MAF_PREFIX,
        help=(
            "Prefix for EAS FRQ files, without .{chrom}.frq. This is passed "
            "to the legacy european_maf_prefix argument in ldsc_utils."
        ),
    )
    parser.add_argument(
        "--african-maf-prefix",
        type=Path,
        default=DEFAULT_AFR_MAF_PREFIX,
        help="Prefix for EAS-aligned African MAF files, without .{chrom}.suffix.",
    )
    parser.add_argument("--african-maf-suffix", default="MAF_afr_v2.txt")
    parser.add_argument("--n-chrom", type=int, default=22)
    parser.add_argument(
        "--allow-w-out-of-range",
        action="store_true",
        help="Allow the point estimate of w to search outside [0, 1].",
    )
    parser.add_argument(
        "--pmix-threshold",
        type=float,
        default=None,
        help="Optional lower bound for pmix. Omit for no threshold.",
    )
    parser.add_argument("--skip-jackknife", action="store_true")
    parser.add_argument("--null-alpha-mix", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--fit-name",
        help="Output stem under --out-dir. Defaults are mode/model specific.",
    )
    parser.add_argument("--alpha-mix-suffix", default="alpha_mix")
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="Validate inputs and print the resolved fit without running.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Allow overwriting existing alpha_mix output files.",
    )
    return parser.parse_args()


def read_trait_list(path: Path) -> list[str]:
    traits = pd.read_csv(path, sep="\t").iloc[:, 0].astype(str).tolist()
    if not traits:
        raise ValueError(f"No traits found in {path}.")
    return traits


def select_traits(args: argparse.Namespace, all_traits: list[str]) -> list[str]:
    if args.trait and args.trait_index is not None:
        raise ValueError("Use either --trait or --trait-index, not both.")

    if args.trait:
        unknown = sorted(set(args.trait) - set(all_traits))
        if unknown:
            raise ValueError(f"Trait(s) not found in {args.trait_list}: {unknown}")
        return args.trait

    if args.mode == "trait-specific":
        if args.trait_index is None:
            raise ValueError("--mode trait-specific requires --trait-index.")
        if args.trait_index < 1 or args.trait_index > len(all_traits):
            raise ValueError(
                f"--trait-index must be in 1-{len(all_traits)}; got {args.trait_index}."
            )
        return [all_traits[args.trait_index - 1]]

    if args.trait_index is not None:
        raise ValueError("--trait-index is only valid with --mode trait-specific.")
    return all_traits


def model_label(args: argparse.Namespace) -> str:
    if args.null_alpha_mix:
        return "null_alpha"
    if args.allow_w_out_of_range:
        return "w_unconstrained"
    return "w_bounded"


def default_fit_name(args: argparse.Namespace, traits: list[str]) -> str:
    if args.fit_name:
        return args.fit_name
    prefix = "joint" if args.mode == "joint" else traits[0]
    label = model_label(args)
    if args.pmix_threshold is not None:
        threshold_label = str(args.pmix_threshold).replace(".", "p")
        label = f"{label}_pmix_threshold_{threshold_label}"
    return f"{prefix}_{label}"


def expected_outputs(out_path_prefix: Path, args: argparse.Namespace) -> list[Path]:
    if args.skip_jackknife:
        return [
            Path(f"{out_path_prefix}.{args.alpha_mix_suffix}.skip_jackknife.txt")
        ]
    outputs = [Path(f"{out_path_prefix}.{args.alpha_mix_suffix}.txt")]
    if not args.null_alpha_mix:
        outputs.append(Path(f"{out_path_prefix}.{args.alpha_mix_suffix}_varying_w.txt"))
    return outputs


def in_sample_annotation_prefixes(args: argparse.Namespace) -> list[Path]:
    if args.in_sample_annotation_prefix:
        return args.in_sample_annotation_prefix
    return [args.grid_annotation_prefix, args.baseline_annotation_prefix]


def check_required_files(args: argparse.Namespace, traits: list[str]) -> None:
    missing: list[Path] = []
    for trait in traits:
        for suffix in REQUIRED_LDSC_SUFFIXES:
            path = args.results_dir / f"{trait}.{suffix}"
            if not path.exists():
                missing.append(path)

    for chrom in range(1, args.n_chrom + 1):
        required = [Path(f"{args.grid_annotation_prefix}.{chrom}.annot.gz")]
        required.extend(
            Path(f"{prefix}.{chrom}.annot.gz")
            for prefix in in_sample_annotation_prefixes(args)
        )
        required.extend(
            [
            Path(f"{args.eas_maf_prefix}.{chrom}.frq"),
            Path(f"{args.african_maf_prefix}.{chrom}.{args.african_maf_suffix}"),
            ]
        )
        missing.extend(path for path in required if not path.exists())

    if missing:
        joined = "\n".join(str(path) for path in missing[:30])
        extra = "" if len(missing) <= 30 else f"\n... and {len(missing) - 30} more"
        raise FileNotFoundError(f"Missing required input files:\n{joined}{extra}")


def check_outputs(out_path_prefix: Path, args: argparse.Namespace) -> None:
    existing = [path for path in expected_outputs(out_path_prefix, args) if path.exists()]
    if existing and not args.force:
        joined = "\n".join(str(path) for path in existing)
        raise FileExistsError(f"Output exists. Use --force to overwrite:\n{joined}")


def main() -> None:
    args = parse_args()
    all_traits = read_trait_list(args.trait_list)
    traits = select_traits(args, all_traits)
    fit_name = default_fit_name(args, traits)
    out_path_prefix = args.out_dir / fit_name

    check_required_files(args, traits)
    if not args.check_only:
        check_outputs(out_path_prefix, args)

    print(f"Mode: {args.mode}")
    print(f"Traits ({len(traits)}): {', '.join(traits)}")
    print(f"Results dir: {args.results_dir}")
    print(f"Output prefix: {out_path_prefix}")
    print(
        "In-sample annotations: "
        + ", ".join(str(prefix) for prefix in in_sample_annotation_prefixes(args))
    )
    print(f"Alpha target grid: {args.grid_annotation_prefix}")
    print(f"Model: {model_label(args)}")
    print(f"pmix threshold: {args.pmix_threshold}")
    print(f"skip jackknife: {args.skip_jackknife}")

    if args.check_only:
        print("Check-only mode passed.")
        return

    import ldsc_utils

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ldsc_utils.get_alpha_from_grid_across_traits_pmix_thresholded(
        results_dir=str(args.results_dir),
        traits=traits,
        in_sample_annotation_prefix_list=[
            str(prefix) for prefix in in_sample_annotation_prefixes(args)
        ],
        grid_annotation_prefix=str(args.grid_annotation_prefix),
        out_path_prefix=str(out_path_prefix),
        european_maf_prefix=str(args.eas_maf_prefix),
        african_maf_prefix=str(args.african_maf_prefix),
        african_maf_suffix=args.african_maf_suffix,
        n_chrom=args.n_chrom,
        allow_w_out_of_range=args.allow_w_out_of_range,
        pmix_threshold=args.pmix_threshold,
        alpha_mix_suffix=args.alpha_mix_suffix,
        null_alpha_mix=args.null_alpha_mix,
        workers=args.workers,
        skip_jackknife=args.skip_jackknife,
    )


if __name__ == "__main__":
    main()
