#!/usr/bin/env python3
"""Create African MAF files aligned to the 1000G EAS reference panel.

This mirrors the EUR notebook workflow in
analyses/make_v2_african_maf_annotations.ipynb: prefer lifted AoU
African allele frequencies when alleles can be harmonized, then fill
remaining values with 1000G YRI frequencies computed on the EAS reference
SNP universe.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


REPO_DIR = Path("/n/groups/price/jordan/h2xancestry")
DEFAULT_EAS_BIM_PREFIX = Path(
    "/n/groups/price/ldsc/reference_files/1000G_EAS_Phase3/plink_files/1000G.EAS.QC"
)
DEFAULT_AOU_AF_TEMPLATE = (
    REPO_DIR / "data/af/afr_unadmixed/chr{chrom}_afr_unadmixed_with_rsid_lifted.tsv"
)
DEFAULT_YRI_PREFIX = (
    REPO_DIR
    / "data/reviews/nature-communications/eas/plink/1000G_YRI_on_EAS/1000G.YRI.on_EAS.QC"
)
DEFAULT_OUT_PREFIX = (
    REPO_DIR / "data/reviews/nature-communications/eas/af/1000G.EAS.QC"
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
        "--eas-bim-prefix",
        type=Path,
        default=DEFAULT_EAS_BIM_PREFIX,
        help="Prefix for 1000G EAS BIM files, without .{chrom}.bim.",
    )
    parser.add_argument(
        "--aou-af-template",
        type=Path,
        default=DEFAULT_AOU_AF_TEMPLATE,
        help="Template for lifted AoU African AF TSV files, with {chrom}.",
    )
    parser.add_argument(
        "--yri-prefix",
        type=Path,
        default=DEFAULT_YRI_PREFIX,
        help="Prefix for local 1000G YRI BIM/FRQ files, without .{chrom}.bim/frq.",
    )
    parser.add_argument(
        "--out-prefix",
        type=Path,
        default=DEFAULT_OUT_PREFIX,
        help="Output prefix, without .{chrom}.MAF_afr_v2.txt.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite existing output files.",
    )
    return parser.parse_args()


def read_bim(path: Path) -> pd.DataFrame:
    return pd.read_csv(
        path,
        sep=r"\s+",
        header=None,
        names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
    )


def read_aou_af(path: Path) -> pd.DataFrame:
    af = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=[
            "#CHROM",
            "POS",
            "ID",
            "REF",
            "ALT",
            "QUAL",
            "FILTER",
            "INFO",
            "FORMAT",
            "SAMPLE",
        ],
    )
    af["MAF_afr"] = pd.to_numeric(af["SAMPLE"], errors="coerce")
    af = af.assign(
        A1=lambda df: df["ALT"],
        A2=lambda df: df["REF"],
        BP=lambda df: df["POS"],
        actual_MAF_afr=lambda df: np.minimum(df["MAF_afr"], 1 - df["MAF_afr"]),
    )
    is_snv = af["REF"].str.len().eq(1) & af["ALT"].str.len().eq(1)
    return af.loc[is_snv].copy()


def swap_alleles(df: pd.DataFrame, maf_col: str, out_col: str) -> pd.DataFrame:
    swapped = df.assign(**{out_col: lambda x: 1 - x[maf_col]}).copy()
    old_a1 = swapped["A1"].copy()
    swapped["A1"] = swapped["A2"]
    swapped["A2"] = old_a1
    return swapped


def make_aou_match_tables(af: pd.DataFrame) -> tuple[pd.DataFrame, ...]:
    by_rsid = af.copy()
    by_rsid["ID"] = by_rsid["ID"].str.split(",")
    by_rsid = by_rsid.explode("ID")
    by_rsid = (
        by_rsid.assign(SNP=lambda df: df["ID"])
        .sort_values("actual_MAF_afr")
        .groupby(["SNP", "A1", "A2"], as_index=False)
        .last()[["SNP", "MAF_afr", "A1", "A2"]]
    )
    rsid_forward = by_rsid.rename(
        columns={"MAF_afr": "MAF_afr_forward_match_rsid"}
    )
    rsid_backward = swap_alleles(
        by_rsid, maf_col="MAF_afr", out_col="MAF_afr_backward_match_rsid"
    )[["SNP", "A1", "A2", "MAF_afr_backward_match_rsid"]]

    by_coord = (
        af.sort_values(["POS", "actual_MAF_afr"])
        .groupby(["POS", "REF", "ALT"], as_index=False)
        .last()
    )
    coord_forward = by_coord.assign(
        MAF_afr_forward_match=lambda df: df["MAF_afr"]
    )[["A1", "A2", "BP", "MAF_afr_forward_match"]]
    coord_backward = swap_alleles(
        by_coord, maf_col="MAF_afr", out_col="MAF_afr_backward_match"
    )[["A1", "A2", "BP", "MAF_afr_backward_match"]]

    return coord_forward, coord_backward, rsid_forward, rsid_backward


def make_yri_match_tables(yri_prefix: Path, chrom: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    yri_bim = read_bim(Path(f"{yri_prefix}.{chrom}.bim"))
    yri_frq = pd.read_csv(Path(f"{yri_prefix}.{chrom}.frq"), sep=r"\s+")
    if len(yri_bim) != len(yri_frq):
        raise ValueError(f"YRI BIM/FRQ row-count mismatch for chromosome {chrom}")

    yri_forward = yri_bim.assign(MAF_YRI_forward=yri_frq["MAF"])
    yri_backward = swap_alleles(
        yri_bim.assign(MAF_YRI=yri_frq["MAF"]),
        maf_col="MAF_YRI",
        out_col="MAF_YRI_backward",
    )
    return (
        yri_forward[["SNP", "A1", "A2", "BP", "MAF_YRI_forward"]],
        yri_backward[["SNP", "A1", "A2", "BP", "MAF_YRI_backward"]],
    )


def first_nonmissing(left: pd.Series, right: pd.Series) -> pd.Series:
    return left.combine_first(right)


def process_chrom(args: argparse.Namespace, chrom: int) -> None:
    out_path = Path(f"{args.out_prefix}.{chrom}.MAF_afr_v2.txt")
    if out_path.exists() and not args.force:
        raise FileExistsError(f"{out_path} exists. Use --force to overwrite.")

    ref = read_bim(Path(f"{args.eas_bim_prefix}.{chrom}.bim"))
    af = read_aou_af(Path(str(args.aou_af_template).format(chrom=chrom)))
    coord_forward, coord_backward, rsid_forward, rsid_backward = make_aou_match_tables(af)
    yri_forward, yri_backward = make_yri_match_tables(args.yri_prefix, chrom)

    matched = (
        ref.merge(coord_forward, how="left", sort=False)
        .merge(coord_backward, how="left", sort=False)
        .merge(rsid_forward, how="left", sort=False)
        .merge(rsid_backward, how="left", sort=False)
        .merge(yri_forward, how="left", sort=False)
        .merge(yri_backward, how="left", sort=False)
    )
    matched = matched.assign(
        MAF_afr_coord=lambda df: first_nonmissing(
            df["MAF_afr_forward_match"], df["MAF_afr_backward_match"]
        ),
        MAF_afr_rsid=lambda df: first_nonmissing(
            df["MAF_afr_forward_match_rsid"], df["MAF_afr_backward_match_rsid"]
        ),
        MAF_YRI=lambda df: first_nonmissing(df["MAF_YRI_forward"], df["MAF_YRI_backward"]),
    ).assign(
        MAF_afr_aou=lambda df: first_nonmissing(df["MAF_afr_coord"], df["MAF_afr_rsid"]),
        MAF_afr=lambda df: first_nonmissing(df["MAF_afr_aou"], df["MAF_YRI"]),
    )

    if len(matched) != len(ref):
        raise ValueError(
            f"Reference row count changed for chromosome {chrom}: "
            f"{len(ref)} -> {len(matched)}"
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    matched[
        ["CHR", "SNP", "BP", "A1", "A2", "MAF_afr", "MAF_afr_aou", "MAF_YRI"]
    ].to_csv(out_path, sep="\t", index=False)
    print(
        f"Wrote {out_path} "
        f"({matched['MAF_afr'].notna().sum()} / {len(matched)} nonmissing MAF_afr)"
    )


def main() -> None:
    args = parse_args()
    for chrom in args.chrom:
        process_chrom(args, chrom)


if __name__ == "__main__":
    main()
