"""Build the EUR-by-YRI annotations used by the YRI sensitivity analysis."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("eur_prefix", help="Prefix for the EUR .<chr>.frq and .<chr>.bim files")
    parser.add_argument("aligned_prefix", help="Prefix for the aligned .<chr>.MAF_afr_v2.txt files")
    parser.add_argument("output_prefix", type=Path, help="Prefix for the output .<chr>.annot.gz files")
    args = parser.parse_args()
    chroms = range(1, 23)

    frames = []
    for chrom in chroms:
        eur = pd.read_csv(f"{args.eur_prefix}.{chrom}.frq", sep=r"\s+")
        yri = pd.read_csv(f"{args.aligned_prefix}.{chrom}.MAF_afr_v2.txt", sep="\t")
        if not eur["SNP"].equals(yri["SNP"]):
            raise ValueError(f"SNP order differs on chromosome {chrom}")
        frames.append(eur.assign(
            MAF_eur=np.minimum(eur["MAF"], 1 - eur["MAF"]),
            MAF_yri=np.minimum(yri["MAF_YRI"], 1 - yri["MAF_YRI"]),
        ))

    common = pd.concat(frames, ignore_index=True).query("MAF_eur >= 0.05")
    eur_edges = np.quantile(common["MAF_eur"], np.linspace(0, 1, 11))
    eur_edges[0] = 0.05
    yri_edges = np.r_[0, 0.005, eur_edges]
    eur_labels = pd.cut(common["MAF_eur"], eur_edges, precision=4, include_lowest=True)
    yri_labels = pd.cut(common["MAF_yri"], yri_edges, precision=4, include_lowest=True)
    if yri_labels.isna().any():
        raise ValueError("Missing or out-of-range YRI MAF in the common EUR SNP set")
    combined = ("eur_maf_" + eur_labels.astype(str) + "_yri_maf_" + yri_labels.astype(str)).str.replace(" ", "")
    indicators = pd.get_dummies(pd.DataFrame({"combined_bin": combined}), dtype=int)
    columns = indicators.columns.tolist()
    keys = ["CHR", "SNP", "A1", "A2"]
    common_annotations = common[keys].join(indicators)
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    for chrom in chroms:
        bim = pd.read_csv(f"{args.eur_prefix}.{chrom}.bim", sep="\t", header=None,
                          names=["CHR", "SNP", "CM", "BP", "A1", "A2"])
        result = bim.merge(common_annotations.query("CHR == @chrom"), on=keys, how="left")
        result[columns] = result[columns].fillna(0).astype(int)
        result[["CHR", "BP", "SNP", "CM", *columns]].to_csv(
            f"{args.output_prefix}.{chrom}.annot.gz", sep="\t", index=False)


if __name__ == "__main__":
    main()
