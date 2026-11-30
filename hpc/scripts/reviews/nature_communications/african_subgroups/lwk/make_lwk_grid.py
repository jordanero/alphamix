#!/usr/bin/env python3
"""Build and audit the 120-cell EUR-by-LWK MAF-grid annotations."""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path

import numpy as np
import pandas as pd


REPO = Path("/n/groups/price/jordan/h2xancestry")
ROOT = REPO / "data/reviews/nature-communications/african_subgroups/lwk"
DEFAULT_REF = Path(
    "/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/1000G.EUR.QC"
)
DEFAULT_MAF = ROOT / "af/1000G.EUR.QC"
DEFAULT_GRID = ROOT / "ldscores/maf_grid_lwk/maf_grid_lwk"
YRI_GRID = REPO / "data/ldscores/1000G_EUR_Phase3/maf_grid_yri/maf_grid_yri"
EXPECTED_ROWS = 9_997_231
EXPECTED_COMMON = 5_961_159


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-prefix", type=Path, default=DEFAULT_REF)
    parser.add_argument("--maf-prefix", type=Path, default=DEFAULT_MAF)
    parser.add_argument("--out-prefix", type=Path, default=DEFAULT_GRID)
    parser.add_argument("--yri-grid-prefix", type=Path, default=YRI_GRID)
    parser.add_argument("--check-only", action="store_true")
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_bim(path: Path) -> pd.DataFrame:
    return pd.read_csv(
        path,
        sep=r"\s+",
        header=None,
        names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
    )


def interval_labels(edges: np.ndarray) -> list[str]:
    cut = pd.cut(pd.Series([edges[0]], dtype=float), bins=edges, precision=4, include_lowest=True)
    return [str(value).replace(" ", "") for value in cut.cat.categories]


def stage_frame(frame: pd.DataFrame, final: Path, *, compression: str | None = None) -> Path:
    final.parent.mkdir(parents=True, exist_ok=True)
    temp = final.with_name(f".{final.name}.tmp.{os.getpid()}")
    if temp.exists():
        raise FileExistsError(temp)
    frame.to_csv(temp, sep="\t", index=False, compression=compression)
    return temp


def load_chrom(args: argparse.Namespace, chrom: int) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, str]:
    bim_path = Path(f"{args.reference_prefix}.{chrom}.bim")
    frq_path = Path(f"{args.reference_prefix}.{chrom}.frq")
    maf_path = Path(f"{args.maf_prefix}.{chrom}.MAF_lwk_v2.txt")
    validation_path = ROOT / f"validation/maf/chr{chrom}.tsv"
    for path in (bim_path, frq_path, maf_path, validation_path):
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(path)
    ref = read_bim(bim_path)
    eur = pd.read_csv(frq_path, sep=r"\s+")
    maf = pd.read_csv(maf_path, sep="\t")
    validation = pd.read_csv(validation_path, sep="\t")
    if len(validation) != 1 or str(validation.loc[0, "output_sha256"]) != sha256(maf_path):
        raise ValueError(f"{maf_path}: hash does not match chromosome validation")
    if len(ref) != len(eur) or len(ref) != len(maf):
        raise ValueError(f"Chromosome {chrom}: BIM/FRQ/LWK row counts differ")
    for column in ("CHR", "SNP", "A1", "A2"):
        ref_values = ref[column].astype(str).to_numpy()
        if not np.array_equal(ref_values, eur[column].astype(str).to_numpy()):
            raise ValueError(f"Chromosome {chrom}: EUR FRQ {column} order differs from BIM")
        if not np.array_equal(ref_values, maf[column].astype(str).to_numpy()):
            raise ValueError(f"Chromosome {chrom}: LWK MAF {column} order differs from BIM")
    if not np.array_equal(ref["BP"].to_numpy(), maf["BP"].to_numpy()):
        raise ValueError(f"Chromosome {chrom}: LWK MAF BP order differs from BIM")
    eur_maf = pd.to_numeric(eur["MAF"], errors="coerce").to_numpy(float)
    eur_maf = np.minimum(eur_maf, 1 - eur_maf)
    raw_lwk = pd.to_numeric(maf["MAF_LWK"], errors="coerce").to_numpy(float)
    lwk_maf = pd.to_numeric(maf["MAF_afr"], errors="coerce").to_numpy(float)
    if (
        not np.isfinite(eur_maf).all()
        or not np.isfinite(raw_lwk).all()
        or not np.isfinite(lwk_maf).all()
        or np.any((eur_maf < 0) | (eur_maf > 0.5))
        or np.any((raw_lwk < 0) | (raw_lwk > 1))
        or np.any((lwk_maf < 0) | (lwk_maf > 0.5))
        or not np.allclose(lwk_maf, np.minimum(raw_lwk, 1 - raw_lwk), atol=1e-12, rtol=0)
    ):
        raise ValueError(f"Chromosome {chrom}: invalid EUR or LWK MAF")
    return ref, eur_maf, lwk_maf, sha256(maf_path)


def main() -> None:
    args = parse_args()
    outputs = [Path(f"{args.out_prefix}.{chrom}.annot.gz") for chrom in range(1, 23)]
    outputs += [
        args.out_prefix.parent / "grid_definition.tsv",
        args.out_prefix.parent / "bin_summary.tsv",
        ROOT / "validation/grid.tsv",
    ]
    existing = [path for path in outputs if path.exists()]
    if existing and not args.check_only:
        raise FileExistsError("Refusing to overwrite outputs:\n" + "\n".join(map(str, existing)))

    common_values: list[np.ndarray] = []
    total_rows = 0
    for chrom in range(1, 23):
        ref, eur_maf, _, _ = load_chrom(args, chrom)
        total_rows += len(ref)
        common_values.append(eur_maf[eur_maf >= 0.05])
    all_common = np.concatenate(common_values)
    if total_rows != EXPECTED_ROWS or len(all_common) != EXPECTED_COMMON:
        raise ValueError(
            f"Unexpected EUR universe: rows={total_rows}, common={len(all_common)}"
        )
    eur_edges = np.quantile(all_common, q=np.linspace(0, 1, 11))
    eur_edges[0] = 0.05
    lwk_edges = np.concatenate(([0.0, 0.005], eur_edges))
    if not np.all(np.diff(eur_edges) > 0) or not np.all(np.diff(lwk_edges) > 0):
        raise ValueError("MAF-grid bin edges are not strictly increasing")
    eur_labels = interval_labels(eur_edges)
    lwk_labels = interval_labels(lwk_edges)
    labels = [
        f"combined_bin_eur_maf_{eur_label}_lwk_maf_{lwk_label}"
        for eur_label in eur_labels
        for lwk_label in lwk_labels
    ]
    yri_labels = pd.read_csv(
        Path(f"{args.yri_grid_prefix}.1.annot.gz"), sep="\t", nrows=0
    ).columns.tolist()[4:]
    if len(labels) != 120 or [x.replace("_lwk_maf_", "_yri_maf_") for x in labels] != yri_labels:
        raise ValueError("Computed LWK grid labels do not exactly mirror the validated YRI grid")

    if args.check_only:
        print(
            f"Check-only validation passed: {total_rows} rows, {len(all_common)} EUR-common, "
            f"{len(labels)} annotations"
        )
        return

    staged: list[tuple[Path, Path]] = []
    validation_rows: list[dict[str, object]] = []
    counts = np.zeros(120, dtype=np.int64)
    eur_sums = np.zeros(120, dtype=float)
    lwk_sums = np.zeros(120, dtype=float)
    try:
        for chrom in range(1, 23):
            ref, eur_maf, lwk_maf, maf_hash = load_chrom(args, chrom)
            common = eur_maf >= 0.05
            eur_codes = pd.cut(
                eur_maf, bins=eur_edges, labels=False, precision=4, include_lowest=True
            )
            lwk_codes = pd.cut(
                lwk_maf, bins=lwk_edges, labels=False, precision=4, include_lowest=True
            )
            if np.isnan(eur_codes[common]).any() or np.isnan(lwk_codes[common]).any():
                raise ValueError(f"Chromosome {chrom}: common variants fall outside grid bins")
            active = eur_codes[common].astype(int) * len(lwk_labels) + lwk_codes[common].astype(int)
            matrix = np.zeros((len(ref), 120), dtype=np.uint8)
            common_rows = np.flatnonzero(common)
            matrix[common_rows, active] = 1
            row_sums = matrix.sum(axis=1)
            if np.any(row_sums[common] != 1) or np.any(row_sums[~common] != 0):
                raise ValueError(f"Chromosome {chrom}: grid one-hot validation failed")
            chrom_counts = np.bincount(active, minlength=120)
            counts += chrom_counts
            eur_sums += np.bincount(active, weights=eur_maf[common], minlength=120)
            lwk_sums += np.bincount(active, weights=lwk_maf[common], minlength=120)
            annot = pd.concat(
                [
                    ref[["CHR", "BP", "SNP", "CM"]].reset_index(drop=True),
                    pd.DataFrame(matrix, columns=labels),
                ],
                axis=1,
            )
            final = Path(f"{args.out_prefix}.{chrom}.annot.gz")
            temp = stage_frame(annot, final, compression="gzip")
            staged.append((temp, final))
            validation_rows.append({
                "chrom": chrom,
                "n_rows": len(ref),
                "n_eur_common": int(common.sum()),
                "n_grid_columns": 120,
                "n_common_not_one": int(np.sum(row_sums[common] != 1)),
                "n_low_frequency_active": int(np.sum(row_sums[~common] != 0)),
                "maf_path": str(Path(f"{args.maf_prefix}.{chrom}.MAF_lwk_v2.txt").resolve()),
                "maf_sha256": maf_hash,
                "annotation_path": str(final.resolve()),
                "annotation_sha256": sha256(temp),
            })
            print(f"chr{chrom}: rows={len(ref)}, EUR-common={int(common.sum())}, errors=0")

        if np.any(counts == 0):
            empty = [labels[i] for i in np.flatnonzero(counts == 0)]
            raise ValueError(f"Empty LWK grid cells: {empty}")
        definition_rows = []
        for axis, edges, axis_labels in (
            ("EUR", eur_edges, eur_labels), ("LWK", lwk_edges, lwk_labels)
        ):
            for index, label in enumerate(axis_labels):
                definition_rows.append({
                    "axis": axis,
                    "bin_index": index,
                    "lower_edge": edges[index],
                    "upper_edge": edges[index + 1],
                    "display_label": label,
                })
        definition = pd.DataFrame(definition_rows)
        summary = pd.DataFrame({
            "annotation": labels,
            "n_variants": counts,
            "mean_maf_eur": eur_sums / counts,
            "mean_maf_lwk": lwk_sums / counts,
        })
        validation = pd.DataFrame(validation_rows)
        validation = pd.concat(
            [validation, pd.DataFrame([{
                "chrom": "ALL",
                "n_rows": int(validation["n_rows"].sum()),
                "n_eur_common": int(validation["n_eur_common"].sum()),
                "n_grid_columns": 120,
                "n_common_not_one": int(validation["n_common_not_one"].sum()),
                "n_low_frequency_active": int(validation["n_low_frequency_active"].sum()),
                "maf_path": "",
                "maf_sha256": "",
                "annotation_path": "",
                "annotation_sha256": "",
            }])],
            ignore_index=True,
        )
        for frame, final in (
            (definition, args.out_prefix.parent / "grid_definition.tsv"),
            (summary, args.out_prefix.parent / "bin_summary.tsv"),
            (validation, ROOT / "validation/grid.tsv"),
        ):
            staged.append((stage_frame(frame, final), final))
        for temp, final in staged:
            os.replace(temp, final)
        staged.clear()
        print(f"Wrote 22 LWK grid annotations and validation under {args.out_prefix.parent}")
    finally:
        for temp, _ in staged:
            if temp.exists():
                temp.unlink()


if __name__ == "__main__":
    main()
