#!/usr/bin/env python3
"""Create EAS baselineLD v2.2 files with MAFbin annotations removed."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


REPO_DIR = Path("/n/groups/price/jordan/h2xancestry")
DEFAULT_BASELINE_PREFIX = Path(
    "/n/groups/price/ldsc/reference_files/1000G_EAS_Phase3/baselineLD_v2.2/baselineLD"
)
DEFAULT_OUT_PREFIX = (
    REPO_DIR
    / "data/reviews/nature-communications/eas/ldscores/baselineLD2.2_no_maf_bins/baselineLD_no_maf_bins"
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
        "--baseline-prefix",
        type=Path,
        default=DEFAULT_BASELINE_PREFIX,
        help="Input baselineLD prefix, without .{chrom}.*.",
    )
    parser.add_argument(
        "--out-prefix",
        type=Path,
        default=DEFAULT_OUT_PREFIX,
        help="Output prefix, without .{chrom}.*.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite existing output files.",
    )
    return parser.parse_args()


def assert_can_write(paths: list[Path], force: bool) -> None:
    existing = [path for path in paths if path.exists()]
    if existing and not force:
        joined = "\n".join(str(path) for path in existing)
        raise FileExistsError(f"Output exists. Use --force to overwrite:\n{joined}")


def process_chrom(args: argparse.Namespace, chrom: int) -> None:
    annot_path = Path(f"{args.baseline_prefix}.{chrom}.annot.gz")
    ldscore_path = Path(f"{args.baseline_prefix}.{chrom}.l2.ldscore.gz")
    m_path = Path(f"{args.baseline_prefix}.{chrom}.l2.M")
    m_5_50_path = Path(f"{args.baseline_prefix}.{chrom}.l2.M_5_50")

    out_annot_path = Path(f"{args.out_prefix}.{chrom}.annot.gz")
    out_ldscore_path = Path(f"{args.out_prefix}.{chrom}.l2.ldscore.gz")
    out_m_path = Path(f"{args.out_prefix}.{chrom}.l2.M")
    out_m_5_50_path = Path(f"{args.out_prefix}.{chrom}.l2.M_5_50")
    outputs = [out_annot_path, out_ldscore_path, out_m_path, out_m_5_50_path]
    assert_can_write(outputs, args.force)
    out_annot_path.parent.mkdir(parents=True, exist_ok=True)

    annot = pd.read_csv(annot_path, sep="\t")
    annot_cols = annot.columns.tolist()[4:]
    keep_annot_cols = [col for col in annot_cols if not col.startswith("MAFbin")]
    removed_annot_cols = [col for col in annot_cols if col.startswith("MAFbin")]
    if not removed_annot_cols:
        raise ValueError(f"No MAFbin annotation columns found in {annot_path}")

    annot[["CHR", "BP", "SNP", "CM"] + keep_annot_cols].to_csv(
        out_annot_path, sep="\t", index=False
    )

    ldscore = pd.read_csv(ldscore_path, sep="\t")
    removed_ldscore_cols = [
        col for col in ldscore.columns.tolist()[3:] if col.startswith("MAFbin")
    ]
    if len(removed_ldscore_cols) != len(removed_annot_cols):
        raise ValueError(
            f"MAFbin count mismatch for chromosome {chrom}: "
            f"{len(removed_annot_cols)} annot vs {len(removed_ldscore_cols)} ldscore"
        )
    ldscore.drop(columns=removed_ldscore_cols).to_csv(
        out_ldscore_path, sep="\t", index=False
    )

    keep_indices = [
        idx for idx, col in enumerate(annot_cols) if not col.startswith("MAFbin")
    ]
    for in_path, out_path in [(m_path, out_m_path), (m_5_50_path, out_m_5_50_path)]:
        m = pd.read_csv(in_path, sep="\t", header=None)
        if m.shape[1] != len(annot_cols):
            raise ValueError(
                f"{in_path} has {m.shape[1]} columns, expected {len(annot_cols)}"
            )
        m.iloc[:, keep_indices].to_csv(out_path, sep="\t", index=False, header=False)

    print(
        f"Wrote chromosome {chrom}: kept {len(keep_annot_cols)} baseline columns, "
        f"removed {len(removed_annot_cols)} MAFbin columns"
    )


def main() -> None:
    args = parse_args()
    for chrom in args.chrom:
        process_chrom(args, chrom)


if __name__ == "__main__":
    main()
