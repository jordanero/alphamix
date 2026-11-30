#!/usr/bin/env python3
"""Create pA x pEAS MAF-grid LDSC annotations for 1000G EAS.

The binning mirrors the production EUR grid:

1. Restrict grid variants to common in-sample ancestry MAF, here EAS MAF >= 0.05.
2. Compute 10 in-sample common-MAF quantile bins.
3. Cross those bins with African MAF bins [0, 0.005, 0.05] plus the same
   common-MAF quantile boundaries.

By default the column names use `eas_maf` so EAS-facing outputs do not
refer to the in-sample MAF axis as European MAF. Shared downstream
utilities may still use legacy argument names such as `european_maf_prefix`
for backwards compatibility with existing EUR analyses.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


REPO_DIR = Path("/n/groups/price/jordan/h2xancestry")
DEFAULT_EAS_PREFIX = Path(
    "/n/groups/price/ldsc/reference_files/1000G_EAS_Phase3/plink_files/1000G.EAS.QC"
)
DEFAULT_AFR_PREFIX = (
    REPO_DIR / "data/reviews/nature-communications/eas/af/1000G.EAS.QC"
)
DEFAULT_OUT_PREFIX = (
    REPO_DIR / "data/reviews/nature-communications/eas/ldscores/maf_grid/maf_grid"
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--chrom",
        type=int,
        nargs="+",
        default=list(range(1, 23)),
        help="Chromosome(s) to process. Default: 1-22.",
    )
    parser.add_argument(
        "--eas-prefix",
        type=Path,
        default=DEFAULT_EAS_PREFIX,
        help="Prefix for 1000G EAS BIM/FRQ files, without .{chrom}.bim/frq.",
    )
    parser.add_argument(
        "--african-maf-prefix",
        type=Path,
        default=DEFAULT_AFR_PREFIX,
        help="Prefix for EAS-aligned African MAF files.",
    )
    parser.add_argument(
        "--african-maf-suffix",
        default="MAF_afr_v2.txt",
        help="Suffix after .{chrom}. for EAS-aligned African MAF files.",
    )
    parser.add_argument(
        "--out-prefix",
        type=Path,
        default=DEFAULT_OUT_PREFIX,
        help="Output annotation prefix, without .{chrom}.annot.gz.",
    )
    parser.add_argument(
        "--in-sample-label",
        default="eas_maf",
        help="Label used in annotation names for EAS MAF bins.",
    )
    parser.add_argument(
        "--allow-missing-african-maf",
        action="store_true",
        help="Leave common EAS variants with missing African MAF unannotated.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite existing output files.",
    )
    return parser.parse_args()


def check_outputs(args: argparse.Namespace) -> None:
    outputs = [
        Path(f"{args.out_prefix}.{chrom}.annot.gz") for chrom in args.chrom
    ] + [
        args.out_prefix.parent / "n_variants_per_maf_grid_bin.csv",
        args.out_prefix.parent / "bin_maf_means.csv",
    ]
    existing = [path for path in outputs if path.exists()]
    if existing and not args.force:
        joined = "\n".join(str(path) for path in existing)
        raise FileExistsError(f"Output exists. Use --force to overwrite:\n{joined}")


def read_bim(prefix: Path, chrom: int) -> pd.DataFrame:
    return pd.read_csv(
        Path(f"{prefix}.{chrom}.bim"),
        sep=r"\s+",
        header=None,
        names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
    )


def read_chrom_maf(args: argparse.Namespace, chrom: int) -> pd.DataFrame:
    eas_frq = pd.read_csv(Path(f"{args.eas_prefix}.{chrom}.frq"), sep=r"\s+").rename(
        columns={"MAF": "MAF_eas"}
    )
    afr_path = Path(
        f"{args.african_maf_prefix}.{chrom}.{args.african_maf_suffix}"
    )
    afr_maf = pd.read_csv(afr_path, sep="\t")

    merge_cols = ["CHR", "SNP", "A1", "A2"]
    maf = eas_frq.merge(
        afr_maf[merge_cols + ["BP", "MAF_afr", "MAF_afr_aou", "MAF_YRI"]],
        on=merge_cols,
        how="left",
        sort=False,
        validate="one_to_one",
    )
    maf = maf.assign(
        MAF_eas=lambda df: np.minimum(df["MAF_eas"], 1 - df["MAF_eas"]),
        MAF_afr=lambda df: np.minimum(df["MAF_afr"], 1 - df["MAF_afr"]),
    )
    return maf


def format_cut(cut: pd.Series) -> pd.Series:
    return cut.astype(str).str.replace(" ", "", regex=False)


def make_grid(args: argparse.Namespace, maf_df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    common_eas = maf_df["MAF_eas"] >= 0.05
    missing_common = common_eas & maf_df["MAF_afr"].isna()
    if missing_common.any() and not args.allow_missing_african_maf:
        n_missing = int(missing_common.sum())
        raise ValueError(
            f"{n_missing} common EAS variants have missing African MAF. "
            "Use --allow-missing-african-maf to leave them unannotated."
        )

    eas_common_bins = np.quantile(
        maf_df.loc[common_eas, "MAF_eas"], q=np.linspace(0, 1, 11)
    )
    eas_common_bins[0] = 0.05
    afr_bins = np.concatenate([np.array([0.0, 0.005]), eas_common_bins])

    maf_binned = maf_df.loc[common_eas & maf_df["MAF_afr"].notna()].copy()
    eas_cut = pd.cut(
        maf_binned["MAF_eas"],
        bins=eas_common_bins,
        precision=4,
        include_lowest=True,
    )
    afr_cut = pd.cut(
        maf_binned["MAF_afr"],
        bins=afr_bins,
        precision=4,
        include_lowest=True,
    )
    maf_binned = maf_binned.assign(
        in_sample_maf_bin=format_cut(eas_cut),
        afr_maf_bin=format_cut(afr_cut),
    ).assign(
        combined_bin=lambda df: [
            f"{args.in_sample_label}_{e}_afr_maf_{a}"
            for e, a in zip(df["in_sample_maf_bin"], df["afr_maf_bin"])
        ]
    )

    eas_bin_labels = [str(x).replace(" ", "") for x in eas_cut.cat.categories]
    afr_bin_labels = [str(x).replace(" ", "") for x in afr_cut.cat.categories]
    expected_dummy_labels = [
        f"combined_bin_{args.in_sample_label}_{e}_afr_maf_{a}"
        for e in eas_bin_labels
        for a in afr_bin_labels
    ]

    dummy_matrix = pd.get_dummies(maf_binned[["combined_bin"]], dtype=int)
    for label in expected_dummy_labels:
        if label not in dummy_matrix.columns:
            dummy_matrix[label] = 0
    dummy_matrix = dummy_matrix[expected_dummy_labels].assign(
        CHR=maf_binned["CHR"],
        SNP=maf_binned["SNP"],
        A1=maf_binned["A1"],
        A2=maf_binned["A2"],
    )

    summary_dir = args.out_prefix.parent
    summary_dir.mkdir(parents=True, exist_ok=True)
    maf_binned.groupby("combined_bin", observed=False).size().rename(
        "n_variants"
    ).reset_index().to_csv(summary_dir / "n_variants_per_maf_grid_bin.csv", index=False)
    maf_binned.groupby("combined_bin", observed=False)[["MAF_eas", "MAF_afr"]].mean(
    ).reset_index().to_csv(summary_dir / "bin_maf_means.csv", index=False)

    return dummy_matrix, expected_dummy_labels


def write_annotations(
    args: argparse.Namespace, dummy_matrix: pd.DataFrame, dummy_labels: list[str]
) -> None:
    for chrom in args.chrom:
        out_path = Path(f"{args.out_prefix}.{chrom}.annot.gz")

        ref = read_bim(args.eas_prefix, chrom)
        ref_annotated = (
            ref.merge(
                dummy_matrix.query("CHR == @chrom"),
                how="left",
                validate="one_to_one",
            )
            .fillna({label: 0 for label in dummy_labels})
        )
        ref_annotated[dummy_labels] = ref_annotated[dummy_labels].astype(int)
        ref_annotated[["CHR", "BP", "SNP", "CM"] + dummy_labels].to_csv(
            out_path, sep="\t", index=False
        )
        print(f"Wrote {out_path}")


def main() -> None:
    args = parse_args()
    check_outputs(args)
    maf_df = pd.concat([read_chrom_maf(args, chrom) for chrom in args.chrom])
    dummy_matrix, dummy_labels = make_grid(args, maf_df)
    write_annotations(args, dummy_matrix, dummy_labels)
    print(f"Annotation columns: {len(dummy_labels)}")


if __name__ == "__main__":
    main()
