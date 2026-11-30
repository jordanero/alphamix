#!/usr/bin/env python3
"""Create chromosome-correct pure-YRI MAF moment files and audit the YRI grid."""

from __future__ import annotations

import argparse
import hashlib
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd


REPO_DIR = Path("/n/groups/price/jordan/h2xancestry")
DEFAULT_SOURCE_PREFIX = (
    REPO_DIR / "data/af/1000G_EUR_Phase3/1000G.EUR.QC"
)
DEFAULT_BIM_PREFIX = Path(
    "/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/"
    "1000G.EUR.QC"
)
DEFAULT_EUR_MAF_PREFIX = DEFAULT_BIM_PREFIX
DEFAULT_GRID_PREFIX = (
    REPO_DIR / "data/ldscores/1000G_EUR_Phase3/maf_grid_yri/maf_grid_yri"
)
DEFAULT_OUTPUT_ROOT = (
    REPO_DIR
    / "data/reviews/nature-communications/african_subgroups/yri_correction"
)
DEFAULT_OUT_PREFIX = DEFAULT_OUTPUT_ROOT / "af/1000G.EUR.QC"
DEFAULT_VALIDATION_PATH = DEFAULT_OUTPUT_ROOT / "validation.tsv"
GRID_LABEL_RE = re.compile(
    r"^combined_bin_eur_maf_[\(\[](?P<eur_lo>[-0-9.eE]+),"
    r"(?P<eur_hi>[-0-9.eE]+)\]_yri_maf_[\(\[]"
    r"(?P<yri_lo>[-0-9.eE]+),(?P<yri_hi>[-0-9.eE]+)\]$"
)
ERROR_COLUMNS = (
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


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-prefix", type=Path, default=DEFAULT_SOURCE_PREFIX)
    parser.add_argument("--source-suffix", default="MAF_afr_v2.txt")
    parser.add_argument("--bim-prefix", type=Path, default=DEFAULT_BIM_PREFIX)
    parser.add_argument("--eur-maf-prefix", type=Path, default=DEFAULT_EUR_MAF_PREFIX)
    parser.add_argument("--grid-prefix", type=Path, default=DEFAULT_GRID_PREFIX)
    parser.add_argument("--out-prefix", type=Path, default=DEFAULT_OUT_PREFIX)
    parser.add_argument("--out-suffix", default="MAF_yri_only.txt")
    parser.add_argument(
        "--validation-path", type=Path, default=DEFAULT_VALIDATION_PATH
    )
    parser.add_argument("--n-chrom", type=int, default=22)
    parser.add_argument("--chunk-size", type=int, default=50_000)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def required_paths(args: argparse.Namespace, chrom: int) -> list[Path]:
    return [
        Path(f"{args.source_prefix}.{chrom}.{args.source_suffix}"),
        Path(f"{args.bim_prefix}.{chrom}.bim"),
        Path(f"{args.eur_maf_prefix}.{chrom}.frq"),
        Path(f"{args.grid_prefix}.{chrom}.annot.gz"),
    ]


def output_path(args: argparse.Namespace, chrom: int) -> Path:
    return Path(f"{args.out_prefix}.{chrom}.{args.out_suffix}")


def preflight(args: argparse.Namespace) -> None:
    if args.n_chrom < 1 or args.chunk_size < 1:
        raise ValueError("--n-chrom and --chunk-size must be positive.")
    missing = [
        path
        for chrom in range(1, args.n_chrom + 1)
        for path in required_paths(args, chrom)
        if not path.is_file() or path.stat().st_size == 0
    ]
    if missing:
        preview = "\n".join(str(path) for path in missing[:30])
        extra = "" if len(missing) <= 30 else f"\n... and {len(missing) - 30} more"
        raise FileNotFoundError(f"Missing required inputs:\n{preview}{extra}")

    inputs = {
        path.resolve()
        for chrom in range(1, args.n_chrom + 1)
        for path in required_paths(args, chrom)
    }
    intended = [output_path(args, chrom) for chrom in range(1, args.n_chrom + 1)]
    intended.append(args.validation_path)
    collisions = [path for path in intended if path.resolve() in inputs]
    if collisions:
        joined = "\n".join(str(path) for path in collisions)
        raise ValueError(f"Refusing output/input path collision:\n{joined}")

    if args.check_only:
        return
    existing = [path for path in intended if path.exists()]
    if existing and not args.force:
        preview = "\n".join(str(path) for path in existing[:30])
        extra = "" if len(existing) <= 30 else f"\n... and {len(existing) - 30} more"
        raise FileExistsError(f"Output exists. Use --force to overwrite:\n{preview}{extra}")


def parse_grid_labels(labels: list[str], chrom: int) -> tuple[np.ndarray, ...]:
    if len(labels) != 120:
        raise ValueError(f"Chromosome {chrom}: expected 120 grid labels; found {len(labels)}.")
    matches = [GRID_LABEL_RE.match(label) for label in labels]
    bad = [label for label, match in zip(labels, matches) if match is None]
    if bad:
        raise ValueError(f"Chromosome {chrom}: unrecognized grid labels: {bad[:3]}")
    return tuple(
        np.array([float(match.group(group)) for match in matches])
        for group in ("eur_lo", "eur_hi", "yri_lo", "yri_hi")
    )


def stage_to_csv(frame: pd.DataFrame, path: Path, force: bool) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and not force:
        raise FileExistsError(path)
    temp_path = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    if temp_path.exists():
        raise FileExistsError(f"Staging path already exists: {temp_path}")
    frame.to_csv(temp_path, sep="\t", index=False)
    return temp_path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_chromosome(args: argparse.Namespace, chrom: int) -> tuple[pd.DataFrame, dict[str, object]]:
    source_path, bim_path, eur_path, grid_path = required_paths(args, chrom)
    source = pd.read_csv(source_path, sep="\t")
    required_source = {"CHR", "SNP", "BP", "A1", "A2", "MAF_YRI"}
    missing_columns = sorted(required_source - set(source.columns))
    if missing_columns:
        raise ValueError(f"{source_path}: missing columns {missing_columns}")

    bim = pd.read_csv(
        bim_path,
        sep=r"\s+",
        header=None,
        names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
    )
    eur = pd.read_csv(eur_path, sep=r"\s+")
    if not {"CHR", "SNP", "MAF"}.issubset(eur.columns):
        raise ValueError(f"{eur_path}: expected CHR, SNP, and MAF columns")

    raw_yri = pd.to_numeric(source["MAF_YRI"], errors="coerce").to_numpy(float)
    folded_yri = np.minimum(raw_yri, 1.0 - raw_yri)
    finite_yri = folded_yri[np.isfinite(folded_yri)]
    n_source = len(source)
    n_bim = len(bim)
    n_eur = len(eur)
    stats: dict[str, object] = {
        "chrom": chrom,
        "n_rows": n_source,
        "n_bim_rows": n_bim,
        "n_eur_freq_rows": n_eur,
        "n_grid_rows": 0,
        "n_grid_columns": 0,
        "n_eur_common": 0,
        "n_yri_zero": int(np.sum(folded_yri == 0)),
        "maf_yri_min": float(finite_yri.min()) if finite_yri.size else np.nan,
        "maf_yri_max": float(finite_yri.max()) if finite_yri.size else np.nan,
        "source_path": str(source_path.resolve()),
        "bim_path": str(bim_path.resolve()),
        "eur_freq_path": str(eur_path.resolve()),
        "grid_path": str(grid_path.resolve()),
        "wrong_source_chromosome": int(np.sum(source["CHR"].to_numpy() != chrom)),
        "wrong_bim_chromosome": int(np.sum(bim["CHR"].to_numpy() != chrom)),
        "wrong_eur_freq_chromosome": int(np.sum(eur["CHR"].to_numpy() != chrom)),
        "wrong_grid_chromosome": 0,
        "source_duplicate_snps": int(source["SNP"].duplicated().sum()),
        "source_missing_yri": int(np.sum(~np.isfinite(raw_yri))),
        "source_yri_out_of_range": int(
            np.sum(np.isfinite(raw_yri) & ((raw_yri < 0) | (raw_yri > 1)))
        ),
        "bim_row_mismatch": abs(n_source - n_bim),
        "bim_snp_mismatch": 0,
        "bim_bp_mismatch": 0,
        "bim_allele_mismatch": 0,
        "eur_freq_row_mismatch": abs(n_source - n_eur),
        "eur_freq_snp_mismatch": 0,
        "eur_freq_missing_maf": 0,
        "eur_freq_maf_out_of_range": 0,
        "grid_row_mismatch": 0,
        "grid_snp_mismatch": 0,
        "grid_bp_mismatch": 0,
        "grid_nonbinary_values": 0,
        "grid_multiple_assignments": 0,
        "grid_common_not_one": 0,
        "grid_low_frequency_active": 0,
        "grid_interval_mismatch": 0,
    }

    if n_source == n_bim:
        stats["bim_snp_mismatch"] = int(
            np.sum(source["SNP"].astype(str).to_numpy() != bim["SNP"].astype(str).to_numpy())
        )
        stats["bim_bp_mismatch"] = int(
            np.sum(source["BP"].to_numpy() != bim["BP"].to_numpy())
        )
        stats["bim_allele_mismatch"] = int(
            np.sum(
                (source["A1"].astype(str).to_numpy() != bim["A1"].astype(str).to_numpy())
                | (source["A2"].astype(str).to_numpy() != bim["A2"].astype(str).to_numpy())
            )
        )
    if n_source == n_eur:
        stats["eur_freq_snp_mismatch"] = int(
            np.sum(source["SNP"].astype(str).to_numpy() != eur["SNP"].astype(str).to_numpy())
        )

    grid_columns = pd.read_csv(grid_path, sep="\t", nrows=0).columns.tolist()[4:]
    stats["n_grid_columns"] = len(grid_columns)
    eur_lo, eur_hi, yri_lo, yri_hi = parse_grid_labels(grid_columns, chrom)

    offset = 0
    for grid in pd.read_csv(grid_path, sep="\t", chunksize=args.chunk_size):
        n_chunk = len(grid)
        source_chunk = source.iloc[offset : offset + n_chunk]
        eur_chunk = eur.iloc[offset : offset + n_chunk]
        if len(source_chunk) != n_chunk or len(eur_chunk) != n_chunk:
            stats["grid_row_mismatch"] = abs(n_source - (offset + n_chunk))
            break
        stats["grid_snp_mismatch"] += int(
            np.sum(
                grid["SNP"].astype(str).to_numpy()
                != source_chunk["SNP"].astype(str).to_numpy()
            )
        )
        stats["grid_bp_mismatch"] += int(
            np.sum(grid["BP"].to_numpy() != source_chunk["BP"].to_numpy())
        )
        stats["wrong_grid_chromosome"] += int(
            np.sum(grid["CHR"].to_numpy() != chrom)
        )
        values = grid[grid_columns].apply(pd.to_numeric, errors="coerce").to_numpy()
        stats["grid_nonbinary_values"] += int(
            np.sum(~np.isfinite(values) | ((values != 0) & (values != 1)))
        )
        row_sums = np.nansum(values, axis=1)
        stats["grid_multiple_assignments"] += int(np.sum(row_sums > 1))

        eur_maf = pd.to_numeric(eur_chunk["MAF"], errors="coerce").to_numpy(float)
        stats["eur_freq_missing_maf"] += int(np.sum(~np.isfinite(eur_maf)))
        stats["eur_freq_maf_out_of_range"] += int(
            np.sum(np.isfinite(eur_maf) & ((eur_maf < 0) | (eur_maf > 1)))
        )
        eur_maf = np.minimum(eur_maf, 1.0 - eur_maf)
        yri_maf = folded_yri[offset : offset + n_chunk]
        common = eur_maf >= 0.05
        stats["n_eur_common"] += int(np.sum(common))
        stats["grid_common_not_one"] += int(np.sum(row_sums[common] != 1))
        stats["grid_low_frequency_active"] += int(np.sum(row_sums[~common] != 0))

        active_rows = np.flatnonzero(row_sums == 1)
        if active_rows.size:
            active_columns = values[active_rows].argmax(axis=1)
            observed_eur = eur_maf[active_rows]
            observed_yri = yri_maf[active_rows]
            in_interval = (
                (observed_eur > eur_lo[active_columns])
                & (observed_eur <= eur_hi[active_columns])
                & (observed_yri > yri_lo[active_columns])
                & (observed_yri <= yri_hi[active_columns])
            )
            stats["grid_interval_mismatch"] += int(np.sum(~in_interval))
        offset += n_chunk

    stats["n_grid_rows"] = offset
    stats["grid_row_mismatch"] += abs(n_source - offset)

    errors = {column: int(stats[column]) for column in ERROR_COLUMNS if stats[column]}
    if errors:
        raise ValueError(f"Chromosome {chrom} validation failed: {errors}")

    output = source[["CHR", "SNP", "BP", "A1", "A2", "MAF_YRI"]].copy()
    output.insert(5, "MAF_afr", folded_yri)
    if output["MAF_afr"].isna().any() or not output["MAF_afr"].between(0, 0.5).all():
        raise ValueError(f"Chromosome {chrom}: invalid output MAF_afr values")
    stats["output_path"] = str(output_path(args, chrom))
    return output, stats


def validation_total(rows: list[dict[str, object]]) -> dict[str, object]:
    total: dict[str, object] = {"chrom": "ALL"}
    sum_columns = [
        "n_rows",
        "n_bim_rows",
        "n_eur_freq_rows",
        "n_grid_rows",
        "n_eur_common",
        "n_yri_zero",
        *ERROR_COLUMNS,
    ]
    for column in sum_columns:
        total[column] = sum(int(row[column]) for row in rows)
    total["n_grid_columns"] = rows[0]["n_grid_columns"]
    total["maf_yri_min"] = min(float(row["maf_yri_min"]) for row in rows)
    total["maf_yri_max"] = max(float(row["maf_yri_max"]) for row in rows)
    for column in ("source_path", "bim_path", "eur_freq_path", "grid_path"):
        total[column] = ""
    total["output_path"] = ""
    total["sha256"] = ""
    return total


def main() -> None:
    args = parse_args()
    preflight(args)
    validation_rows: list[dict[str, object]] = []
    hashes: list[str] = []
    staged: list[tuple[Path, Path]] = []

    try:
        for chrom in range(1, args.n_chrom + 1):
            output, stats = validate_chromosome(args, chrom)
            path = output_path(args, chrom)
            if not args.check_only:
                temp_path = stage_to_csv(output, path, args.force)
                stats["sha256"] = sha256(temp_path)
                hashes.append(str(stats["sha256"]))
                staged.append((temp_path, path))
            else:
                stats["sha256"] = ""
            validation_rows.append(stats)
            print(
                f"chr{chrom}: rows={stats['n_rows']}, "
                f"EUR-common={stats['n_eur_common']}, errors=0"
            )

        if not args.check_only and len(set(hashes)) != args.n_chrom:
            raise ValueError("Pure-YRI output files are not chromosome-unique by SHA-256.")

        validation = pd.DataFrame(validation_rows + [validation_total(validation_rows)])
        if args.check_only:
            print("Check-only validation passed for all chromosomes; no files written.")
            return

        validation_temp = stage_to_csv(validation, args.validation_path, args.force)
        staged.append((validation_temp, args.validation_path))
        for temp_path, final_path in staged:
            os.replace(temp_path, final_path)
        staged.clear()
        print(f"Wrote {args.n_chrom} pure-YRI MAF files under {args.out_prefix.parent}")
        print(f"Wrote {args.validation_path}")
    finally:
        for temp_path, _ in staged:
            if temp_path.exists():
                temp_path.unlink()


if __name__ == "__main__":
    main()
