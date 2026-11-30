# Alpha mix revision code

These scripts cover the revision of *Per-allele disease and complex trait effect size variance and SNP function are predominantly West African MAF-dependent in European populations*. The original README describes the base analyses. The additions below follow the final manuscript and supplement.

## Example: fit alpha mix from prepared bins

From the repository root, use conda to set up Python 3.11 and the dependencies in `example/requirements.txt`.

```sh
conda create -n alphamix-demo --override-channels -c conda-forge python=3.11 --file example/requirements.txt
conda activate alphamix-demo
python example/fit.py
```

Expected output:

```text
w = 0.8000
alpha_mix = -0.4000
```

The example starts after stratified LD score regression. It calls the manuscript's fitting objective on 15 synthetic bins for one trait. Each bin has three synthetic SNPs. The effect-size variance was generated at `w = 0.8`, `alpha_mix = -0.4` and scale `1e-5`. It needs a normal desktop CPU, with no accelerator or controlled data. In a clean environment on macOS 26.5.1 (Apple silicon), installing the pinned packages from a local conda-forge mirror took 10 seconds. Downloading the packages over the internet adds time. The first run took 24 seconds, and subsequent runs took about 2 seconds. The test used Python 3.11.14 and the versions listed in `example/requirements.txt`.

To fit your own prepared bins, run `python example/fit.py path/to/bins.tsv`. Use the published table header. `n_snps` is the number of SNPs in the bin. `mean_p_a` and `mean_p_e` are means of the African and European MAFs. The other frequency columns contain the mean of each squared MAF and the mean of their product, each calculated across SNPs in the bin. `mean_beta_sq` is the per-allele effect-size variance estimate for that bin and trait. The moment columns let the fitter compute the mean of `pmix * (1 - pmix)` at any weight. See *Methods → Estimation of alpha-mix parameters* for the objective.

## Revision analysis entry points

The `hpc/` directory contains the cluster layout, including `scripts/` and the modified `ldsc/`. Set up that layout in a writable analysis directory. The batch files retain the original cluster paths and Slurm settings. Adjust their project root, reference and summary-statistic paths, log locations, account, partition and conda environment paths for your cluster before running. For S-LDSC on Linux, use the bundled modified LDSC 1.0.1. The archived environment used Python 2.7.15, NumPy 1.16.0, pandas 0.20.0, SciPy 0.18.0, bitarray 0.8.3 and pybedtools 0.7.10. See `ldsc/environment.yml` for its base configuration. Fitting used Python 3.11.7, pandas 2.1.4, NumPy 1.26.3, SciPy 1.11.4 and tqdm 4.65.0. The reference preparation scripts use PLINK 1.90b7.7.

Use the 1000 Genomes Phase 3 reference, ancestry-specific baseline-LD v2.2 annotations, matching regression weights, formatted GWAS metadata and summary statistics, and the allele-frequency inputs described in the manuscript. The manuscript’s Data Availability section identifies the access routes. Public summary statistics, S-LDSC outputs and unadmixed African MAF estimates are linked from [the data repository](https://zenodo.org/records/18292998). The All of Us preparation and analysis require authorized Workbench access, and UK Biobank individual data require authorized access. The desktop example can be run independently.

Paths in the following workflow notes are relative to `hpc/`. The revision workflows are under `scripts/reviews/nature_communications/`.

| Manuscript result | Steps in order |
| --- | --- |
| Figure 6 and Supplementary Table 12, eight East Asian traits | Run `scripts/make_eas_trait_list.sh`. In `eas/`, run `run_QC_YRI1000G_on_reference_snps.sh`, `make_eas_aligned_african_maf.py`, `make_eas_maf_grid_annotations.py`, `make_eas_baseline_no_maf_bins.py`, `compute_maf_grid_ldscores.sh`, `run_sldsc_maf_grid.sh`, `run_alpha_mix_joint.sh` and `run_alpha_mix_null.sh`. |
| Supplementary Figure 24, matched European traits | In `eur_nh2_matched/`, use `match_eur_traits_to_eas_nh2.py` with the selected East Asian trait list and the European heritability and genetic-correlation metadata. Run `run_sldsc_matched_eur_maf_grid.sh` for array indices 1–8, then `run_alpha_mix_matched_eur_joint.sh`. |
| Supplementary Figure 17, YRI | Prepare the YRI frequencies with `scripts/run_QC_YRI1000G.sh` and align them to the EUR reference with the first section of `notebooks/make_v2_african_maf_annotations.ipynb`. Run `python make_yri_grid.py EUR_PREFIX ALIGNED_PREFIX GRID_PREFIX` from `african_subgroups/yri_correction/`. Use the resulting grid prefix in the two LD score and S-LDSC scripts. Use `scripts/run_ldsc_2/baselineLD2.2_plus_maf_grid_yri/compute_ldscores.sh` and `run_ldsc.sh` for the grid LD scores and trait results. Run `run_make_yri_moment_files.sh` and `run_alpha_mix_joint.sh` from `yri_correction/` to use YRI MAF in the fit. |
| Supplementary Figure 18, LWK | In `african_subgroups/lwk/`, run `run_prepare_lwk_keep.sh`, `run_extract_lwk.sh`, `run_align_lwk_maf.sh`, `run_make_lwk_grid.sh`, `run_compute_ldscores.sh`, `run_sldsc.sh` and `run_alpha_mix_joint.sh`. The European trait list and LD reference are the same as in the primary analysis. |
| Supplementary Figure 19, χ² sensitivity | In `infinitesimal_effects/`, run `run_sldsc_chisq50.sh` for the 50 European traits. Submit `run_alpha_mix_joint.sh --fit-name inf_joint_w_unconstrained` on those outputs. |
| Supplementary Figures 4 and 11–12, All of Us | Run [`all_of_us/notebooks/05_revisions.ipynb`](all_of_us/notebooks/05_revisions.ipynb) in the V8 Workbench with the MAF, PLINK and VAT files from notebooks 01–03. Set `ALPHAMIX_AOU_ROOT` if the directory containing `data/` is outside `/home/jupyter`. The confusion matrices use all eligible SNPs. The later section uses only SNPs classified as synonymous or nonsynonymous. |

The revision notebook used Python 3.10.16, pandas 2.0.3, NumPy 1.24.4, statsmodels 0.14.4, SciPy 1.11.4 and tqdm 4.67.1. Parquet I/O uses the Workbench’s Parquet engine. Figure tables are written to `data/download/` within the Workbench.

## Revision plots

The scripts in `local/revision1/` take the exported result tables as inputs. They ran with R 4.5.2, tidyverse 2.0.0, cowplot 1.2.0, latex2exp 0.9.6, ggthemes 5.1.0, data.table 1.17.8 and scales 1.4.0. Set `ALPHAMIX_PLOT_INPUTS` to the directory containing the input filenames read by a script and `ALPHAMIX_PLOT_OUTPUTS` to the directory for its plot and table exports. The two coding-only scripts take the same directory arguments as `NS_CODING_INPUT_DIR` and `NS_CODING_OUTPUT_DIR`. Create the output directory before running `Rscript local/revision1/<script>.R`.

| Script | Input for the revision figure |
| --- | --- |
| `eas_figure.R` | The eight-trait East Asian `joint_w_unconstrained.alpha_mix_varying_w.txt`. |
| `eas_downsample.R` | `alkes_eas_8_w_unconstrained.alpha_mix_varying_w.txt` from the matched EUR fit. |
| `YRI_figure.R` | The corrected `yri_corrected_w_unconstrained.alpha_mix.txt` and `.alpha_mix_varying_w.txt`. |
| `LWK_figure.R` | `lwk_w_unconstrained.alpha_mix_varying_w.txt` from the final LWK fit. |
| `inf_figure.R` | The χ² cutoff joint profile, named `inf_joint_w_unconstrained.alpha_mix_varying_w.txt` for plotting. |
| `confusion_matrices.R` | `confusion_matrices.csv` from the revision notebook. |
| `non_synonymous_coding_figure.R` | The coding-only joint MAF table, stratified proportion tables, and prediction exports from the revision notebook. |
| `non_synonymous_coding_figure_2.R` | The coding-only mixture profile and `ns_coding_p_mix_fit_summary.csv` from the revision notebook. |
| `figure_1.R` and `figure_3_revision1.R` | The original analyses' summary tables used for the revised Figure 1 and Figure 3 plots. |
