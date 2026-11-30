#!/usr/bin/env python3
"""Fit the corrected-protocol 50-trait EUR alpha_mix model using LWK MAF."""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd


REPO = Path("/n/groups/price/jordan/h2xancestry")
sys.path.append(str(REPO / "scripts"))
ROOT = REPO / "data/reviews/nature-communications/african_subgroups/lwk"
TRAITS = REPO / "data/sumstats/jordans_trait_list.txt"
RESULTS = ROOT / "sldsc/baselineLD2.2_plus_maf_grid_lwk"
GRID = ROOT / "ldscores/maf_grid_lwk/maf_grid_lwk"
BASELINE = REPO / "data/ldscores/1000G_EUR_Phase3/baselineLD2.2_no_maf_bins/baselineLD_no_maf_bins"
EUR = Path("/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/1000G.EUR.QC")
LWK = ROOT / "af/1000G.EUR.QC"
OUT_DIR = ROOT / "alpha_mix/baselineLD2.2_plus_maf_grid_lwk"
FIT_NAME = "lwk_w_unconstrained"
FIT_COLUMNS = [
    "alpha_mean", "alpha_se", "alpha_point_estimate", "w_mean", "w_se",
    "w_point_estimate", "loss_mean", "loss_se", "loss_point_estimate",
]
PROFILE_COLUMNS = [
    "w", "alpha_mean", "alpha_se", "alpha_point_estimate", "loss_mean",
    "loss_se", "loss_point_estimate",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trait-list", type=Path, default=TRAITS)
    parser.add_argument("--results-dir", type=Path, default=RESULTS)
    parser.add_argument("--grid-prefix", type=Path, default=GRID)
    parser.add_argument("--baseline-prefix", type=Path, default=BASELINE)
    parser.add_argument("--eur-maf-prefix", type=Path, default=EUR)
    parser.add_argument("--lwk-maf-prefix", type=Path, default=LWK)
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--fit-name", default=FIT_NAME)
    parser.add_argument("--check-only", action="store_true")
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_outputs(prefix: Path) -> None:
    result_path = Path(f"{prefix}.alpha_mix.txt")
    profile_path = Path(f"{prefix}.alpha_mix_varying_w.txt")
    result = pd.read_csv(result_path, sep="\t")
    profile = pd.read_csv(profile_path, sep="\t")
    if len(result) != 1 or list(result.columns) != FIT_COLUMNS:
        raise RuntimeError(f"{result_path}: unexpected schema")
    if len(profile) != 101 or list(profile.columns) != PROFILE_COLUMNS:
        raise RuntimeError(f"{profile_path}: unexpected schema")
    result_numeric = result.apply(pd.to_numeric, errors="coerce")
    profile_numeric = profile.apply(pd.to_numeric, errors="coerce")
    if not np.isfinite(result_numeric.to_numpy(float)).all() or not np.isfinite(profile_numeric.to_numpy(float)).all():
        raise RuntimeError("Non-finite alpha_mix output")
    if (result_numeric[["alpha_se", "w_se", "loss_se"]] < 0).any().any():
        raise RuntimeError("Negative alpha_mix standard error")
    if (profile_numeric[["alpha_se", "loss_se"]] < 0).any().any():
        raise RuntimeError("Negative profile standard error")
    if not np.allclose(profile_numeric["w"], np.linspace(0, 1, 101), atol=1e-12, rtol=0):
        raise RuntimeError("Fixed-w profile is not 0:0.01:1")
    best_w = float(profile_numeric.loc[profile_numeric["loss_point_estimate"].idxmin(), "w"])
    point_w = float(result_numeric.loc[0, "w_point_estimate"])
    if abs(best_w - np.clip(point_w, 0, 1)) > 0.011:
        raise RuntimeError(f"Point/profile w mismatch: point={point_w}, profile={best_w}")


def validate_inputs(args: argparse.Namespace) -> list[str]:
    traits = pd.read_csv(args.trait_list, sep="\t").iloc[:, 0].astype(str).tolist()
    if len(traits) != 50 or len(set(traits)) != 50 or traits[0] != "PASS_Height_Yengo2022":
        raise ValueError("Expected the established ordered list of 50 unique EUR traits")
    grid_manifest_path = ROOT / "validation/grid.tsv"
    sldsc_manifest_path = ROOT / "validation/sldsc.tsv"
    if not grid_manifest_path.is_file() or not sldsc_manifest_path.is_file():
        raise FileNotFoundError("Missing grid or S-LDSC validation manifest")
    grid_manifest = pd.read_csv(grid_manifest_path, sep="\t", dtype={"chrom": str})
    grid_manifest = grid_manifest.loc[grid_manifest["chrom"] != "ALL"].set_index("chrom")
    sldsc_manifest = pd.read_csv(sldsc_manifest_path, sep="\t")
    if len(grid_manifest) != 22 or sldsc_manifest["trait"].astype(str).tolist() != traits:
        raise ValueError("Validation manifests do not match 22 chromosomes and 50 ordered traits")
    labels: list[str] | None = None
    for chrom in range(1, 23):
        maf = Path(f"{args.lwk_maf_prefix}.{chrom}.MAF_lwk_v2.txt")
        annot = Path(f"{args.grid_prefix}.{chrom}.annot.gz")
        eur = Path(f"{args.eur_maf_prefix}.{chrom}.frq")
        baseline = Path(f"{args.baseline_prefix}.{chrom}.annot.gz")
        for path in (maf, annot, eur, baseline):
            if not path.is_file() or path.stat().st_size == 0:
                raise FileNotFoundError(path)
        row = grid_manifest.loc[str(chrom)]
        if sha256(maf) != str(row["maf_sha256"]) or sha256(annot) != str(row["annotation_sha256"]):
            raise ValueError(f"Chromosome {chrom}: MAF/grid hash differs from validation manifest")
        maf_frame = pd.read_csv(maf, sep="\t", usecols=["CHR", "SNP", "MAF_afr", "MAF_LWK"])
        folded = np.minimum(maf_frame["MAF_LWK"], 1 - maf_frame["MAF_LWK"])
        if (
            (maf_frame["CHR"] != chrom).any()
            or maf_frame["SNP"].isna().any()
            or maf_frame["SNP"].duplicated().any()
            or not np.allclose(maf_frame["MAF_afr"], folded, atol=1e-12, rtol=0)
        ):
            raise ValueError(f"{maf}: invalid pure-LWK moments")
        current = pd.read_csv(annot, sep="\t", nrows=0).columns.tolist()[4:]
        if len(current) != 120 or not all("_lwk_maf_" in label for label in current):
            raise ValueError(f"{annot}: expected 120 LWK annotations")
        if labels is None:
            labels = current
        elif current != labels:
            raise ValueError(f"{annot}: annotation order differs from chromosome 1")
    for _, row in sldsc_manifest.iterrows():
        trait = str(row["trait"])
        for suffix, hash_column in (
            ("results", "results_sha256"), ("delete", "delete_sha256"),
            ("part_delete", "part_delete_sha256"), ("blocks", "blocks_sha256"),
            ("log", "log_sha256"),
        ):
            path = args.results_dir / f"{trait}.{suffix}"
            if not path.is_file() or sha256(path) != str(row[hash_column]):
                raise ValueError(f"{path}: missing or changed since S-LDSC validation")
    return traits


def main() -> None:
    args = parse_args()
    traits = validate_inputs(args)
    prefix = args.out_dir / args.fit_name
    outputs = [Path(f"{prefix}.alpha_mix.txt"), Path(f"{prefix}.alpha_mix_varying_w.txt")]
    if any(path.exists() for path in outputs) and not args.check_only:
        raise FileExistsError("Refusing to overwrite existing alpha_mix output")
    print(f"traits: {len(traits)}")
    print(f"results_dir: {args.results_dir}")
    print(f"grid_prefix: {args.grid_prefix}")
    print(f"pure_lwk_maf_prefix: {args.lwk_maf_prefix}")
    print("pure_lwk_maf_suffix: MAF_lwk_v2.txt")
    print(f"output_prefix: {prefix}")
    if args.check_only:
        print("Check-only validation passed.")
        return
    import ldsc_utils

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ldsc_utils.get_alpha_from_grid_across_traits_pmix_thresholded(
        results_dir=str(args.results_dir),
        traits=traits,
        in_sample_annotation_prefix_list=[str(args.grid_prefix), str(args.baseline_prefix)],
        grid_annotation_prefix=str(args.grid_prefix),
        out_path_prefix=str(prefix),
        european_maf_prefix=str(args.eur_maf_prefix),
        african_maf_prefix=str(args.lwk_maf_prefix),
        african_maf_suffix="MAF_lwk_v2.txt",
        n_chrom=22,
        allow_w_out_of_range=True,
        pmix_threshold=None,
        workers=1,
        skip_jackknife=False,
    )
    for path in outputs:
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"Missing expected output: {path}")
    validate_outputs(prefix)


if __name__ == "__main__":
    main()
