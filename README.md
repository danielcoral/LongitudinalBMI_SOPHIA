# Recent BMI trajectories and metabolic profiles at the same BMI

Analysis code for the paper on recent BMI slope and metabolic profiles at
the same BMI across three life stages: ALSPAC (young adults), UK Biobank
(midlife) and the Rotterdam Study (older adults).

Individual-level data are not shared here. UK Biobank data are available to
approved researchers (this work used application 57232); ALSPAC and Rotterdam
analyses were run by each cohort's analysts following
`scripts/21_Guideline.ipynb`, and only model results were shared.

## Contents

- `scripts/`: numbered analysis stages; see `scripts/README.md` for setup,
  stage groups, configured path keys and workflow commands.
- `src/`: reusable analysis and figure helpers.
- `config/config.yaml`: path keys, cohort result keys and each stage's
  inputs, outputs and resource settings.
- `Snakefile`: dependency-aware analysis entry point.
- `environment.yml`: Conda environment specification and direct dependencies.
- `handoffs/Guideline.html`: rendered collaborator analysis guideline.

## Analysis outline

1. Prepare data and 5-year BMI slopes from primary-care weight records
   (01-04, 11).
2. Fit generalized additive models of biomarkers, DXA fat and liver fat on
   age, BMI and slope (05, 12, 13, 22); subsampling and sensitivity analyses
   (06-10, 14-17, 32).
3. Estimate within-cohort lower-versus-upper slope-quartile contrasts at the
   same BMI (36-38); evaluate liver-fat/waist-to-hip-ratio follow-ups
   (35, 46-48).
4. Compare gain, stable and loss contrasts in UK Biobank and Rotterdam
   (33, 34, 39, 40).
5. Evaluate lagged biomarkers, incident outcomes and the Diabetes Prevention
   Program comparison (18-20).
6. Assemble cross-cohort summaries, analysis figures and exported summary
   tables (23-29, 31, 41-45).

Script numbers identify stages; the Snakefile resolves execution order
from their saved-file dependencies.

## Software and execution

`environment.yml` records the Conda environment and direct requirements,
including the additional CRAN installation command. The analysis uses
R 4.5.2 and mgcv 1.9-4. R figures use ggplot2; two optional Python
diagrams use matplotlib.

Create and activate the environment, configure local input and output paths
in `config/config.yaml`, then inspect or run the workflow from this root:

```sh
conda env create --file environment.yml   # first-time setup only
conda activate RLang
snakemake --dry-run --cores 1             # inspect without running
snakemake --cores 4                       # run with data present
```

The numbered scripts read explicit inputs and saved upstream outputs
configured in `config/config.yaml`; the `Snakefile` resolves execution order
from those dependencies. See `scripts/README.md` for stage groups,
configured keys and execution details.

## License

GPL-3.0; see `LICENSE`.
