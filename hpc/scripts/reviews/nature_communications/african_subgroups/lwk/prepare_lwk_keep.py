#!/usr/bin/env python3
"""Create and validate the 76-sample LWK keep file from TGP2261."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import pandas as pd


REPO = Path("/n/groups/price/jordan/h2xancestry")
DEFAULT_SOURCE = Path(
    "/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/TGP2261.txt"
)
DEFAULT_ROOT = REPO / "data/reviews/nature-communications/african_subgroups/lwk"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--keep", type=Path, default=DEFAULT_ROOT / "plink/list_id.txt")
    parser.add_argument(
        "--manifest", type=Path, default=DEFAULT_ROOT / "plink/lwk_samples.tsv"
    )
    parser.add_argument(
        "--validation", type=Path, default=DEFAULT_ROOT / "validation/samples.tsv"
    )
    parser.add_argument("--check-only", action="store_true")
    return parser.parse_args()


def atomic_write(frame: pd.DataFrame, path: Path, *, header: bool) -> None:
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    try:
        frame.to_csv(temp, sep="\t", index=False, header=header)
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


def main() -> None:
    args = parse_args()
    if not args.source.is_file():
        raise FileNotFoundError(args.source)
    panel = pd.read_csv(
        args.source,
        sep=r"\s+",
        header=None,
        names=["IID", "superpopulation", "population"],
        dtype=str,
    )
    if panel["IID"].isna().any() or panel["IID"].duplicated().any():
        raise ValueError(f"Missing or duplicate sample identifiers in {args.source}")
    lwk = panel.loc[panel["population"] == "LWK"].copy()
    if len(lwk) != 76 or lwk["IID"].nunique() != 76:
        raise ValueError(f"Expected 76 unique LWK samples; found {len(lwk)}")
    if set(lwk["superpopulation"]) != {"AFR"}:
        raise ValueError("LWK samples are not all labeled AFR")
    lwk.insert(0, "FID", lwk["IID"])
    keep = lwk[["FID", "IID"]]
    validation = pd.DataFrame(
        [{
            "source": str(args.source.resolve()),
            "n_panel_samples": len(panel),
            "n_lwk_samples": len(lwk),
            "n_unique_lwk_samples": lwk["IID"].nunique(),
            "all_lwk_superpopulation_afr": True,
            "keep_path": str(args.keep.resolve()),
        }]
    )
    print(f"Validated {len(lwk)} LWK samples in {args.source}")
    if args.check_only:
        print("Check-only validation passed; no files written.")
        return
    for path in (args.keep, args.manifest, args.validation):
        if path.exists():
            raise FileExistsError(f"Refusing to overwrite existing output: {path}")
    atomic_write(keep, args.keep, header=False)
    atomic_write(lwk, args.manifest, header=True)
    atomic_write(validation, args.validation, header=True)
    print(f"Wrote {args.keep}, {args.manifest}, and {args.validation}")


if __name__ == "__main__":
    main()
