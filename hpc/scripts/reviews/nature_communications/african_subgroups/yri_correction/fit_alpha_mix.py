#!/usr/bin/env python3
"""Fit the corrected 50-trait EUR alpha_mix model with pure-YRI MAF moments."""

from __future__ import annotations

import argparse
import hashlib
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd


REPO_DIR = Path("/n/groups/price/jordan/h2xancestry")
SCRIPTS_DIR = REPO_DIR / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.append(str(SCRIPTS_DIR))

DEFAULT_ROOT = (
    REPO_DIR
    / "data/reviews/nature-communications/african_subgroups/yri_correction"
)
DEFAULT_TRAIT_LIST = REPO_DIR / "data/sumstats/jordans_trait_list.txt"
DEFAULT_RESULTS_DIR = REPO_DIR / "data/real_traits_2/baselineLD2.2_plus_maf_grid_yri"
DEFAULT_OUT_DIR = DEFAULT_ROOT / "alpha_mix/baselineLD2.2_plus_maf_grid_yri"
DEFAULT_GRID_PREFIX = (
    REPO_DIR / "data/ldscores/1000G_EUR_Phase3/maf_grid_yri/maf_grid_yri"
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
DEFAULT_YRI_MAF_PREFIX = DEFAULT_ROOT / "af/1000G.EUR.QC"
DEFAULT_VALIDATION_PATH = DEFAULT_ROOT / "validation.tsv"
REQUIRED_LDSC_SUFFIXES = ("log", "results", "delete", "part_delete", "blocks")
FILTER_RE = re.compile(
    r"Removed (?P<removed>\d+) SNPs with chi\^2 > (?P<cutoff>[0-9.eE+-]+) "
    r"\((?P<retained>\d+) SNPs remain\)"
)
CATEGORIES_RE = re.compile(r"^Categories: (?P<categories>.+)$", re.MULTILINE)
RESULT_COLUMNS = (
    "Category",
    "Prop._SNPs",
    "Prop._h2",
    "Prop._h2_std_error",
    "Enrichment",
    "Enrichment_std_error",
    "Enrichment_p",
    "Coefficient",
    "Coefficient_std_error",
    "Coefficient_z-score",
)
FIT_COLUMNS = (
    "alpha_mean",
    "alpha_se",
    "alpha_point_estimate",
    "w_mean",
    "w_se",
    "w_point_estimate",
    "loss_mean",
    "loss_se",
    "loss_point_estimate",
)
PROFILE_COLUMNS = (
    "w",
    "alpha_mean",
    "alpha_se",
    "alpha_point_estimate",
    "loss_mean",
    "loss_se",
    "loss_point_estimate",
)
MANIFEST_ERROR_COLUMNS = (
    "wrong_source_chromosome",
    "wrong_bim_chromosome",
    "wrong_eur_freq_chromosome",
    "wrong_grid_chromosome",
    "source_duplicate_snps",
    "source_missing_yri",
    "source_yri_out_of_range",
    "bim_row_mismatch",
    "bim_snp_mismatch",
    "bim_bp_mismatch",
    "bim_allele_mismatch",
    "eur_freq_row_mismatch",
    "eur_freq_snp_mismatch",
    "eur_freq_missing_maf",
    "eur_freq_maf_out_of_range",
    "grid_row_mismatch",
    "grid_snp_mismatch",
    "grid_bp_mismatch",
    "grid_nonbinary_values",
    "grid_multiple_assignments",
    "grid_common_not_one",
    "grid_low_frequency_active",
    "grid_interval_mismatch",
)
MANIFEST_REQUIRED_COLUMNS = {
    "chrom",
    "n_rows",
    "n_bim_rows",
    "n_eur_freq_rows",
    "n_grid_rows",
    "n_grid_columns",
    "n_eur_common",
    "n_yri_zero",
    "maf_yri_min",
    "maf_yri_max",
    "source_path",
    "bim_path",
    "eur_freq_path",
    "grid_path",
    "output_path",
    "sha256",
    *MANIFEST_ERROR_COLUMNS,
}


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
    parser.add_argument("--yri-maf-prefix", type=Path, default=DEFAULT_YRI_MAF_PREFIX)
    parser.add_argument("--yri-maf-suffix", default="MAF_yri_only.txt")
    parser.add_argument(
        "--validation-path", type=Path, default=DEFAULT_VALIDATION_PATH
    )
    parser.add_argument("--fit-name", default="yri_corrected_w_unconstrained")
    parser.add_argument("--n-chrom", type=int, default=22)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--skip-jackknife", action="store_true")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def read_traits(path: Path) -> list[str]:
    if not path.is_file():
        raise FileNotFoundError(path)
    traits = pd.read_csv(path, sep="\t").iloc[:, 0].astype(str).tolist()
    if len(traits) != 50 or len(set(traits)) != 50:
        raise ValueError(f"Expected 50 unique traits in {path}; found {len(traits)} rows.")
    if traits[0] != "PASS_Height_Yengo2022":
        raise ValueError(
            "The established YRI fit requires PASS_Height_Yengo2022 first so its "
            "block file defines the shared MAF-moment jackknife."
        )
    return traits


def expected_outputs(prefix: Path, skip_jackknife: bool) -> list[Path]:
    if skip_jackknife:
        return [Path(f"{prefix}.alpha_mix.skip_jackknife.txt")]
    return [
        Path(f"{prefix}.alpha_mix.txt"),
        Path(f"{prefix}.alpha_mix_varying_w.txt"),
    ]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_moment_manifest(args: argparse.Namespace) -> pd.DataFrame:
    if not args.validation_path.is_file():
        raise FileNotFoundError(args.validation_path)
    validation = pd.read_csv(args.validation_path, sep="\t", dtype={"chrom": str})
    missing_columns = sorted(MANIFEST_REQUIRED_COLUMNS - set(validation.columns))
    if missing_columns:
        raise ValueError(
            f"{args.validation_path}: missing manifest columns {missing_columns}"
        )
    chromosome_rows = validation[validation["chrom"] != "ALL"].copy()
    total_rows = validation[validation["chrom"] == "ALL"]
    if len(total_rows) != 1:
        raise ValueError(f"{args.validation_path}: expected exactly one ALL row")
    if len(chromosome_rows) != args.n_chrom:
        raise ValueError(
            f"{args.validation_path}: expected {args.n_chrom} chromosome rows; "
            f"found {len(chromosome_rows)}"
        )
    expected_chromosomes = {str(chrom) for chrom in range(1, args.n_chrom + 1)}
    if set(chromosome_rows["chrom"]) != expected_chromosomes:
        raise ValueError(f"{args.validation_path}: chromosome labels are not 1-22")

    required_nonmissing = sorted(
        MANIFEST_REQUIRED_COLUMNS - {"chrom"}
    )
    if chromosome_rows[required_nonmissing].isna().any().any():
        raise ValueError(f"{args.validation_path}: missing chromosome-level values")
    error_values = chromosome_rows[list(MANIFEST_ERROR_COLUMNS)].apply(
        pd.to_numeric, errors="raise"
    )
    nonzero = {
        column: int(error_values[column].sum())
        for column in MANIFEST_ERROR_COLUMNS
        if int(error_values[column].sum()) != 0
    }
    if nonzero:
        raise ValueError(f"Nonzero validation errors in {args.validation_path}: {nonzero}")
    if int(pd.to_numeric(chromosome_rows["n_rows"]).sum()) != 9_997_231:
        raise ValueError(f"{args.validation_path}: unexpected total reference rows")
    if int(pd.to_numeric(chromosome_rows["n_eur_common"]).sum()) != 5_961_159:
        raise ValueError(f"{args.validation_path}: unexpected EUR-common row count")
    if not (pd.to_numeric(chromosome_rows["n_grid_columns"]) == 120).all():
        raise ValueError(f"{args.validation_path}: grid does not contain 120 columns")
    hashes = chromosome_rows["sha256"].astype(str)
    if (
        not hashes.str.fullmatch(r"[0-9a-f]{64}").all()
        or hashes.nunique() != args.n_chrom
    ):
        raise ValueError(f"{args.validation_path}: invalid or duplicate output SHA-256 values")

    total = total_rows.iloc[0]
    sum_columns = (
        "n_rows",
        "n_bim_rows",
        "n_eur_freq_rows",
        "n_grid_rows",
        "n_eur_common",
        "n_yri_zero",
        *MANIFEST_ERROR_COLUMNS,
    )
    for column in sum_columns:
        observed = int(pd.to_numeric(chromosome_rows[column]).sum())
        if int(total[column]) != observed:
            raise ValueError(
                f"{args.validation_path}: ALL {column} does not equal chromosome sum"
            )
    return chromosome_rows


def validate_annotation_headers(args: argparse.Namespace) -> list[str]:
    grid_labels: list[str] | None = None
    baseline_labels: list[str] | None = None
    for chrom in range(1, args.n_chrom + 1):
        grid_path = Path(f"{args.grid_annotation_prefix}.{chrom}.annot.gz")
        baseline_path = Path(f"{args.baseline_annotation_prefix}.{chrom}.annot.gz")
        grid_header = pd.read_csv(grid_path, sep="\t", nrows=0).columns.tolist()
        baseline_header = pd.read_csv(baseline_path, sep="\t", nrows=0).columns.tolist()
        if grid_header[:4] != ["CHR", "BP", "SNP", "CM"]:
            raise ValueError(f"{grid_path}: unexpected metadata columns")
        if baseline_header[:4] != ["CHR", "BP", "SNP", "CM"]:
            raise ValueError(f"{baseline_path}: unexpected metadata columns")
        current_grid = grid_header[4:]
        current_baseline = baseline_header[4:]
        if len(current_grid) != 120 or len(set(current_grid)) != 120:
            raise ValueError(f"{grid_path}: expected 120 unique grid labels")
        if not all(
            label.startswith("combined_bin_eur_maf_") and "_yri_maf_" in label
            for label in current_grid
        ):
            raise ValueError(f"{grid_path}: labels do not define a YRI-by-EUR grid")
        if len(current_baseline) != 87 or len(set(current_baseline)) != 87:
            raise ValueError(f"{baseline_path}: expected 87 unique baseline labels")
        if grid_labels is None:
            grid_labels = current_grid
            baseline_labels = current_baseline
        elif current_grid != grid_labels or current_baseline != baseline_labels:
            raise ValueError(f"Chromosome {chrom}: annotation headers differ from chr1")

    assert grid_labels is not None and baseline_labels is not None
    return [*(f"{label}L2_0" for label in grid_labels), *(f"{label}L2_1" for label in baseline_labels)]


def validate_fit_outputs(prefix: Path, skip_jackknife: bool) -> None:
    if skip_jackknife:
        path = Path(f"{prefix}.alpha_mix.skip_jackknife.txt")
        frame = pd.read_csv(path, sep="\t")
        if list(frame.columns) != ["alpha", "w", "loss"] or len(frame) != 1:
            raise RuntimeError(f"Invalid skip-jackknife output schema: {path}")
        numeric = frame.apply(pd.to_numeric, errors="coerce").to_numpy(float)
        if not np.isfinite(numeric).all():
            raise RuntimeError(f"Non-finite skip-jackknife output: {path}")
        return

    result_path = Path(f"{prefix}.alpha_mix.txt")
    profile_path = Path(f"{prefix}.alpha_mix_varying_w.txt")
    result = pd.read_csv(result_path, sep="\t")
    if list(result.columns) != list(FIT_COLUMNS) or len(result) != 1:
        raise RuntimeError(f"Invalid alpha_mix result schema: {result_path}")
    result_numeric = result.apply(pd.to_numeric, errors="coerce")
    if not np.isfinite(result_numeric.to_numpy(float)).all():
        raise RuntimeError(f"Non-finite alpha_mix result: {result_path}")
    if (result_numeric[["alpha_se", "w_se", "loss_se"]] < 0).any().any():
        raise RuntimeError(f"Negative alpha_mix standard error: {result_path}")

    profile = pd.read_csv(profile_path, sep="\t")
    if list(profile.columns) != list(PROFILE_COLUMNS) or len(profile) != 101:
        raise RuntimeError(f"Invalid fixed-w profile schema: {profile_path}")
    profile_numeric = profile.apply(pd.to_numeric, errors="coerce")
    if not np.isfinite(profile_numeric.to_numpy(float)).all():
        raise RuntimeError(f"Non-finite fixed-w profile: {profile_path}")
    if (profile_numeric[["alpha_se", "loss_se"]] < 0).any().any():
        raise RuntimeError(f"Negative fixed-w profile standard error: {profile_path}")
    expected_w = np.linspace(0, 1, 101)
    if not np.allclose(profile_numeric["w"], expected_w, atol=1e-12, rtol=0):
        raise RuntimeError(f"Fixed-w profile does not span 0 to 1 by 0.01: {profile_path}")
    best_w = float(
        profile_numeric.loc[profile_numeric["loss_point_estimate"].idxmin(), "w"]
    )
    point_w = float(result_numeric.loc[0, "w_point_estimate"])
    if abs(best_w - np.clip(point_w, 0, 1)) > 0.011:
        raise RuntimeError(
            f"Point/profile w mismatch: point={point_w}, profile minimum={best_w}"
        )


def validate_inputs(args: argparse.Namespace, traits: list[str]) -> None:
    if args.n_chrom != 22:
        raise ValueError("The correction is defined for exactly 22 autosomes.")
    if args.workers < 1:
        raise ValueError("--workers must be at least 1.")
    manifest = validate_moment_manifest(args)
    manifest = manifest.set_index("chrom", drop=False)
    row_counts = dict(
        zip(manifest["chrom"], pd.to_numeric(manifest["n_rows"]).astype(int))
    )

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
            Path(f"{args.yri_maf_prefix}.{chrom}.{args.yri_maf_suffix}"),
        ]
        missing.extend(path for path in required if not path.is_file() or path.stat().st_size == 0)
    if missing:
        preview = "\n".join(str(path) for path in missing[:30])
        extra = "" if len(missing) <= 30 else f"\n... and {len(missing) - 30} more"
        raise FileNotFoundError(f"Missing required inputs:\n{preview}{extra}")

    expected_categories = validate_annotation_headers(args)

    for chrom in range(1, args.n_chrom + 1):
        path = Path(f"{args.yri_maf_prefix}.{chrom}.{args.yri_maf_suffix}")
        row = manifest.loc[str(chrom)]
        if Path(str(row["output_path"])).resolve() != path.resolve():
            raise ValueError(f"{path}: path does not match validation manifest")
        expected_grid_path = Path(f"{args.grid_annotation_prefix}.{chrom}.annot.gz")
        expected_eur_path = Path(f"{args.eur_maf_prefix}.{chrom}.frq")
        if Path(str(row["grid_path"])).resolve() != expected_grid_path.resolve():
            raise ValueError(f"{path}: manifest was validated against another grid")
        if Path(str(row["eur_freq_path"])).resolve() != expected_eur_path.resolve():
            raise ValueError(f"{path}: manifest was validated against another EUR MAF file")
        observed_hash = sha256(path)
        if observed_hash != str(row["sha256"]):
            raise ValueError(f"{path}: SHA-256 does not match validation manifest")

        frame = pd.read_csv(
            path, sep="\t", usecols=["CHR", "SNP", "MAF_afr", "MAF_YRI"]
        )
        if len(frame) != row_counts[str(chrom)]:
            raise ValueError(f"{path}: row count does not match validation manifest")
        maf = pd.to_numeric(frame["MAF_afr"], errors="coerce")
        raw_yri = pd.to_numeric(frame["MAF_YRI"], errors="coerce")
        folded_yri = np.minimum(raw_yri, 1 - raw_yri)
        if (
            (frame["CHR"] != chrom).any()
            or frame["SNP"].isna().any()
            or frame["SNP"].duplicated().any()
            or maf.isna().any()
            or raw_yri.isna().any()
            or not maf.between(0, 0.5).all()
            or not raw_yri.between(0, 1).all()
            or not np.allclose(maf, folded_yri, atol=1e-12, rtol=0)
        ):
            raise ValueError(f"{path}: invalid chromosome or pure-YRI MAF values")

    invalid: list[str] = []
    expected_blocks = set(range(200))
    for trait in traits:
        log_path = args.results_dir / f"{trait}.log"
        log_text = log_path.read_text()
        filter_matches = list(FILTER_RE.finditer(log_text))
        category_matches = list(CATEGORIES_RE.finditer(log_text))
        if "Analysis finished at" not in log_text:
            invalid.append(f"{log_path}: S-LDSC did not finish successfully")
        if len(filter_matches) != 1:
            invalid.append(
                f"{log_path}: expected one chi-square filter record; "
                f"found {len(filter_matches)}"
            )
        if len(category_matches) != 1:
            invalid.append(
                f"{log_path}: expected one Categories record; found {len(category_matches)}"
            )
        else:
            observed_log_categories = category_matches[0].group("categories").split()
            expected_log_categories = [
                category.replace("[", "").replace("]", "")
                for category in expected_categories
            ]
            if observed_log_categories != expected_log_categories:
                invalid.append(f"{log_path}: annotation category sequence mismatch")

        results_path = args.results_dir / f"{trait}.results"
        results = pd.read_csv(results_path, sep="\t")
        if list(results.columns) != list(RESULT_COLUMNS) or len(results) != 207:
            invalid.append(f"{results_path}: unexpected results schema")
        elif results["Category"].astype(str).tolist() != expected_categories:
            invalid.append(f"{results_path}: annotation category sequence mismatch")
        else:
            results_numeric = results.drop(columns=["Category"]).apply(
                pd.to_numeric, errors="coerce"
            )
            finite = np.isfinite(results_numeric.to_numpy(float))
            enrichment_p_index = results_numeric.columns.get_loc("Enrichment_p")
            allowed_missing = np.zeros_like(finite, dtype=bool)
            allowed_missing[:, enrichment_p_index] = (
                results["Category"].astype(str).to_numpy() == "baseL2_1"
            )
            if not (finite | allowed_missing).all():
                invalid.append(f"{results_path}: non-finite numeric result")

        delete_path = args.results_dir / f"{trait}.delete"
        delete = pd.read_csv(delete_path, sep=r"\s+", header=None)
        if delete.shape != (200, 1) or not np.isfinite(
            delete.apply(pd.to_numeric, errors="coerce").to_numpy(float)
        ).all():
            invalid.append(f"{delete_path}: expected finite shape (200, 1)")

        part_delete_path = args.results_dir / f"{trait}.part_delete"
        part_delete = pd.read_csv(part_delete_path, sep=r"\s+", header=None)
        if part_delete.shape != (200, 207) or not np.isfinite(
            part_delete.apply(pd.to_numeric, errors="coerce").to_numpy(float)
        ).all():
            invalid.append(f"{part_delete_path}: expected finite shape (200, 207)")

        blocks_path = args.results_dir / f"{trait}.blocks"
        blocks_frame = pd.read_csv(blocks_path, sep="\t", usecols=["SNP", "block"])
        blocks = pd.to_numeric(blocks_frame["block"], errors="coerce")
        if blocks_frame["SNP"].isna().any() or blocks_frame["SNP"].duplicated().any():
            invalid.append(f"{blocks_path}: missing or duplicate SNP identifiers")
        if blocks.isna().any() or not (blocks % 1 == 0).all():
            invalid.append(f"{blocks_path}: non-integer or missing block labels")
        elif set(blocks.astype(int).unique()) != expected_blocks:
            invalid.append(f"{blocks_path}: block labels are not exactly 0-199")
        if len(filter_matches) == 1:
            retained = int(filter_matches[0].group("retained"))
            if len(blocks_frame) != retained:
                invalid.append(
                    f"{blocks_path}: rows={len(blocks_frame)} but log retained={retained}"
                )
    if invalid:
        preview = "\n".join(invalid[:30])
        extra = "" if len(invalid) <= 30 else f"\n... and {len(invalid) - 30} more"
        raise ValueError(f"Invalid S-LDSC inputs:\n{preview}{extra}")


def main() -> None:
    args = parse_args()
    traits = read_traits(args.trait_list)
    out_prefix = args.out_dir / args.fit_name
    validate_inputs(args, traits)

    existing = [path for path in expected_outputs(out_prefix, args.skip_jackknife) if path.exists()]
    if existing and not args.check_only and not args.force:
        joined = "\n".join(str(path) for path in existing)
        raise FileExistsError(f"Output exists. Use --force to overwrite:\n{joined}")

    resolved = {
        "traits": len(traits),
        "trait_list": str(args.trait_list),
        "sldsc_results": str(args.results_dir),
        "grid_annotation_prefix": str(args.grid_annotation_prefix),
        "baseline_annotation_prefix": str(args.baseline_annotation_prefix),
        "eur_maf_prefix": str(args.eur_maf_prefix),
        "pure_yri_maf_prefix": str(args.yri_maf_prefix),
        "pure_yri_maf_suffix": args.yri_maf_suffix,
        "output_prefix": str(out_prefix),
        "allow_w_out_of_range_point_fit": True,
        "pmix_threshold": None,
        "skip_jackknife": args.skip_jackknife,
    }
    for key, value in resolved.items():
        print(f"{key}: {value}")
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
        african_maf_prefix=str(args.yri_maf_prefix),
        african_maf_suffix=args.yri_maf_suffix,
        n_chrom=args.n_chrom,
        allow_w_out_of_range=True,
        pmix_threshold=None,
        workers=args.workers,
        skip_jackknife=args.skip_jackknife,
    )

    for path in expected_outputs(out_prefix, args.skip_jackknife):
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"Expected alpha_mix output was not created: {path}")
    validate_fit_outputs(out_prefix, args.skip_jackknife)


if __name__ == "__main__":
    main()
