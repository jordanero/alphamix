#!/usr/bin/env python3
"""Align one chromosome of LWK allele frequencies to the EUR reference BIM."""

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
DEFAULT_PLINK = ROOT / "plink/1000G.LWK.on_EUR.QC"
DEFAULT_OUT = ROOT / "af/1000G.EUR.QC"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrom", type=int, required=True)
    parser.add_argument("--reference-prefix", type=Path, default=DEFAULT_REF)
    parser.add_argument("--plink-prefix", type=Path, default=DEFAULT_PLINK)
    parser.add_argument("--out-prefix", type=Path, default=DEFAULT_OUT)
    parser.add_argument(
        "--keep", type=Path, default=ROOT / "plink/list_id.txt"
    )
    parser.add_argument(
        "--validation-dir", type=Path, default=ROOT / "validation/maf"
    )
    parser.add_argument("--check-only", action="store_true")
    return parser.parse_args()


def read_bim(path: Path) -> pd.DataFrame:
    return pd.read_csv(
        path,
        sep=r"\s+",
        header=None,
        names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_write(frame: pd.DataFrame, path: Path) -> None:
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    try:
        frame.to_csv(temp, sep="\t", index=False)
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


def main() -> None:
    args = parse_args()
    chrom = args.chrom
    if chrom not in range(1, 23):
        raise ValueError("--chrom must be 1-22")
    ref_path = Path(f"{args.reference_prefix}.{chrom}.bim")
    plink_base = Path(f"{args.plink_prefix}.{chrom}")
    paths = {
        "bim": Path(f"{plink_base}.bim"),
        "fam": Path(f"{plink_base}.fam"),
        "frq": Path(f"{plink_base}.frq"),
    }
    required = [ref_path, args.keep, *paths.values()]
    missing = [path for path in required if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise FileNotFoundError("Missing inputs:\n" + "\n".join(map(str, missing)))

    ref = read_bim(ref_path)
    extracted = read_bim(paths["bim"])
    frq = pd.read_csv(paths["frq"], sep=r"\s+")
    fam = pd.read_csv(paths["fam"], sep=r"\s+", header=None)
    keep = pd.read_csv(args.keep, sep=r"\s+", header=None, names=["FID", "IID"])
    if len(keep) != 76 or keep["IID"].duplicated().any():
        raise ValueError("LWK keep file does not contain 76 unique samples")
    if len(fam) != 76 or set(fam.iloc[:, 1].astype(str)) != set(keep["IID"].astype(str)):
        raise ValueError(f"{paths['fam']}: samples do not exactly match the LWK keep file")
    if len(frq) != len(extracted):
        raise ValueError("Extracted BIM/FRQ row counts differ")
    for column in ("CHR", "SNP", "A1", "A2"):
        if not np.array_equal(
            extracted[column].astype(str).to_numpy(),
            frq[column].astype(str).to_numpy(),
        ):
            raise ValueError(f"Extracted BIM/FRQ {column} order differs")
    if ref["SNP"].duplicated().any():
        raise ValueError(f"Duplicate SNP identifiers in {ref_path}")
    composite = ["CHR", "SNP", "BP", "A1", "A2"]
    if extracted.duplicated(composite).any():
        raise ValueError(f"Duplicate chromosome/SNP/BP/allele rows in {paths['bim']}")
    raw = pd.to_numeric(frq["MAF"], errors="coerce")
    nchrobs = pd.to_numeric(frq["NCHROBS"], errors="coerce")
    if raw.isna().any() or not raw.between(0, 1).all():
        raise ValueError(f"Invalid LWK allele frequencies in {paths['frq']}")
    if nchrobs.isna().any() or (nchrobs <= 0).any() or (nchrobs > 152).any():
        raise ValueError(f"Invalid LWK NCHROBS in {paths['frq']}")

    extracted = extracted.assign(MAF_LWK=raw.to_numpy(), NCHROBS=nchrobs.to_numpy())
    forward = extracted[composite + ["MAF_LWK", "NCHROBS"]]
    backward = extracted.copy()
    backward[["A1", "A2"]] = backward[["A2", "A1"]].to_numpy()
    backward["MAF_LWK"] = 1 - backward["MAF_LWK"]
    backward = backward[composite + ["MAF_LWK", "NCHROBS"]]

    aligned = ref.merge(
        forward.rename(columns={"MAF_LWK": "MAF_forward", "NCHROBS": "NCHROBS_forward"}),
        on=composite,
        how="left",
        sort=False,
        validate="one_to_one",
    ).merge(
        backward.rename(columns={"MAF_LWK": "MAF_backward", "NCHROBS": "NCHROBS_backward"}),
        on=composite,
        how="left",
        sort=False,
        validate="one_to_one",
    )
    both = aligned["MAF_forward"].notna() & aligned["MAF_backward"].notna()
    if both.any():
        raise ValueError(f"Chromosome {chrom}: {int(both.sum())} ambiguous dual allele matches")
    aligned["MAF_LWK"] = aligned["MAF_forward"].combine_first(aligned["MAF_backward"])
    aligned["NCHROBS"] = aligned["NCHROBS_forward"].combine_first(aligned["NCHROBS_backward"])
    if aligned["MAF_LWK"].isna().any():
        raise ValueError(
            f"Chromosome {chrom}: {int(aligned['MAF_LWK'].isna().sum())} EUR-reference SNPs lack LWK frequency"
        )
    aligned["MAF_afr"] = np.minimum(aligned["MAF_LWK"], 1 - aligned["MAF_LWK"])
    output = aligned[["CHR", "SNP", "BP", "A1", "A2", "MAF_afr", "MAF_LWK", "NCHROBS"]]
    if len(output) != len(ref) or not output["MAF_afr"].between(0, 0.5).all():
        raise ValueError("Aligned LWK MAF output failed row/range validation")

    out_path = Path(f"{args.out_prefix}.{chrom}.MAF_lwk_v2.txt")
    validation_path = args.validation_dir / f"chr{chrom}.tsv"
    validation = pd.DataFrame([{
        "chrom": chrom,
        "n_reference_rows": len(ref),
        "n_extracted_rows": len(extracted),
        "n_extra_extracted_rows": len(extracted) - len(ref),
        "n_lwk_samples": len(fam),
        "n_forward_matches": int(aligned["MAF_forward"].notna().sum()),
        "n_backward_matches": int(aligned["MAF_backward"].notna().sum()),
        "n_missing": int(aligned["MAF_LWK"].isna().sum()),
        "n_lwk_maf_zero": int((output["MAF_afr"] == 0).sum()),
        "nchrobs_min": int(output["NCHROBS"].min()),
        "nchrobs_max": int(output["NCHROBS"].max()),
        "output_path": str(out_path.resolve()),
        "output_sha256": "" if args.check_only else "pending",
    }])
    print(
        f"chr{chrom}: reference={len(ref)}, extracted={len(extracted)}, "
        f"forward={validation.loc[0, 'n_forward_matches']}, "
        f"backward={validation.loc[0, 'n_backward_matches']}, missing=0"
    )
    if args.check_only:
        print("Check-only validation passed; no files written.")
        return
    if out_path.exists() or validation_path.exists():
        raise FileExistsError("Refusing to overwrite existing LWK MAF output/validation")
    atomic_write(output, out_path)
    validation.loc[0, "output_sha256"] = sha256(out_path)
    atomic_write(validation, validation_path)
    print(f"Wrote {out_path} and {validation_path}")


if __name__ == "__main__":
    main()
