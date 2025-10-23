# IBIS Challenge Submission (Team: LoveIsBind)

Our submission predicts PBM, HTS, and SMS binding across multiple TFs using a Gradient Boosting approach (CatBoost) trained on 3–7mer frequency features based on GHTS and CHS input peaks.

## Overview

All models are trained exclusively on k-mer (3–7mer) frequencies generated using the `oligonucleotideFrequency` function from the Biostrings package.

We used a hybrid training strategy, depending on whether a TF fit into a well established family or not:

- **Pooled Models:** TFs within well-defined families (e.g., bHLH) are trained using a single pooled model, with the specific TF name supplied as a categorical feature in addition, to enable TF-specific effects (within the family effect).
- **Singular Models:** All other TFs utilize a dedicated, singular (non-pooled) model.

## Training Data

- **Positive Set:** Sourced from the central 40 bp regions of CHS and GHTS peaks.
  - PBM models use 35 bp sequences derived by center-trimming the 40 bp sequences used for SMS and HTS.
- **Negative Set:** A combination of two sources:
  1.  GC-matched random genomic regions, generated via `genNullSeqs` from the gkmSVM package.
  2.  "Alien peaks" (binding sites from unrelated TF families).
- **Ratios:** The multiplicity of random negatives is set by assay type (10-fold for PBM, 2.5-fold for SMS, 1-fold for HTS). Alien peaks are sampled to approximately match the number of random regions.
- **Augmentation:** All training data (positive and negative) is augmented by including its reverse complement, created using the `reverseComplement` function from the Biostrings package.

## Requirements

- Snakemake (>=9.13.3)
- Apptainer (>=1.3.4)
- Conda (>=23.3.1)

## Data Setup

The `IBIS.test_data.Leaderboard.v3` and `IBIS.train_data.Final.v2` datasets must be downloaded and placed within the `data/` folder before execution.

## Reproducibility

The workflow is managed by Snakemake. The environments are managed by Conda and Singularity/Apptainer.

To reproduce our submission, run:

```bash
snakemake --use-conda --use-singularity --cores 1
```

This will result in the following corresponding submission files being written into the main workflow directory:

```
ibis_pbm_FINALIZED.tsv.gz
ibis_sms_FINALIZED.tsv.gz
ibis_hts_FINALIZED.tsv.gz
```

## Citation

There is no paper or preprint associated with our submission. Feel free to cite the forthcoming general paper of the IBIS challenge.
