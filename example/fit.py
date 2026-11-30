"""Fit alpha mix to one trait using a prepared table of binned SNP estimates."""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "hpc" / "scripts"))
from ldsc_utils import alpha_mix_loss_across_traits


class PreparedBins:
    """Provide the two bin summaries needed by the paper's fitting objective."""

    def __init__(self, bins):
        self.bins = bins

    def get_n_variants(self):
        return self.bins["n_snps"].to_numpy()

    def get_pmix_moments(self, w):
        b = self.bins
        mean_pmix = w * b["mean_p_a"] + (1 - w) * b["mean_p_e"]
        mean_pmix_sq = (
            w**2 * b["mean_p_a_sq"]
            + 2 * w * (1 - w) * b["mean_p_a_p_e"]
            + (1 - w)**2 * b["mean_p_e_sq"]
        )
        return (mean_pmix - mean_pmix_sq).to_numpy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bins", type=Path, nargs="?", default=HERE / "bins.tsv")
    args = parser.parse_args()
    columns = ["n_snps", "mean_p_a", "mean_p_e", "mean_p_a_sq",
               "mean_p_e_sq", "mean_p_a_p_e", "mean_beta_sq"]
    bins = pd.read_csv(args.bins, sep="\t", usecols=columns)
    if bins.empty or not np.isfinite(bins.to_numpy()).all() or (bins["n_snps"] <= 0).any():
        parser.error("The input must have finite values and positive SNP counts in every bin.")

    fit = differential_evolution(
        alpha_mix_loss_across_traits,
        bounds=[(-1.5, 1.5), (-0.5, 1.5)],
        args=(PreparedBins(bins), [bins["mean_beta_sq"].to_numpy()], True),
        seed=0,
    )
    if not fit.success:
        sys.exit(f"Fit did not converge: {fit.message}")
    alpha, w = fit.x
    print(f"w = {w:.4f}")
    print(f"alpha_mix = {alpha:.4f}")


if __name__ == "__main__":
    main()
