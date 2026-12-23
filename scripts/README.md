# Analysis workflow

Run from the project root. `config/config.yaml` owns shared paths and each
stage's inputs, outputs and resource requests; `src/project_setup.R` loads
those paths for R scripts. `Snakefile` resolves the execution order. Its
`all` target requests every configured stage output, including intermediate
files, not just figures and tables.

## Environment

`environment.yml` is the single dependency manifest for the `RLang` Conda
environment. Create it and run the additional CRAN installation command
recorded in `environment.yml`, then activate it before running any commands:

```sh
conda env create --file environment.yml   # first-time setup only
conda activate RLang
```

## Configured path keys

All input and output directories are configured in `config/config.yaml` and
loaded by `src/project_setup.R`:

- `paths.ukb_raw`: UK Biobank source exports required by stages 01-03.
- `paths.ukb_processed`: derived participant-level data, fitted models and
  saved plotting objects.
- `paths.ukb_results`: UK Biobank analysis tables, text summaries and
  `resultdf_UKB.rds`.
- `paths.cross_cohort`: cross-cohort contrasts, support summaries and the
  results digest.
- `paths.plots`: analysis figures and optional diagrams.
- `cohort_results.{ALSPAC,RS,UKB}`: cohort-level model result exports used in
  cross-cohort stages.

## Stages and inputs

- 01: standalone GP weight extraction from `gp_clinical.csv` under
  `paths.ukb_raw`. Stages 02 and 03 require the derived `OnlyWeights_gp.tsv`
  under `paths.ukb_raw`; the DAG does not regenerate it.
- 02-05, 11-13: data preparation, trajectories and primary/imaging/liver-fat
  models. Derived datasets and fitted objects are written under
  `paths.ukb_processed`.
- 06-10, 14-17, 32: subsampling and sensitivity analyses. Stages 06, 14 and
  16 subsample observed records and save results for downstream stages.
- 18-20, 24: lagged biomarkers, incident outcomes, DPP and outcome figure.
- 21: standalone collaborator guideline notebook; `handoffs/Guideline.html` is
  the rendered guideline. Neither is executed by Snakemake.
- 22-23, 27-29: UKB cohort export, cross-cohort summaries, matched contrasts
  and analysis-summary exports. External ALSPAC and Rotterdam model returns
  are inputs configured under `cohort_results`.
- 30: standalone alternative reporting from saved fits; it reuses code from
  05/12/13 and writes overlapping files, including panels used by 31.
- 31: final composites from saved panels, after the producing model and
  subsampling stages.
- 33-41: stable-reference/asymmetry, within-cohort/support and liver-fat
  contrasts, WHR interaction and results digest.
- 42-45: cross-cohort and follow-up figures from saved contrasts and summaries.
- 46-48: separate WHR models, their summaries and liver-fat WHR adjustment.
- 25-26: optional Python diagrams with fixed study wording/counts. Review
  those annotations against current results before using regenerated images.

### Trace a target

Start with the requested analysis output. In `Snakefile`, follow each input
to its producer in `config/config.yaml` or to an external input configured
under `paths.ukb_raw` or `cohort_results`. Stage rules track R helpers,
configuration and `environment.yml`. Stage numbers do not set run order.

- The within-cohort contrast plot (`within_cohort_contrasts.png`, written
  under `paths.plots` by stage 43) uses the CSV from 36, which reads matched
  contrasts from 27, slope-reference contrasts from 33 and the three
  `cohort_results` exports. Stage 22 produces the UKB export from saved
  trajectory and biomarker/imaging data and fits; ALSPAC and Rotterdam
  returns are external inputs with no local producer.
- Stage 42 uses the support summary from 37, which reads tables from 29.
  Stage 44 uses contrasts from 36, 38 and 47; stage 45 reads the common
  grid from 39, which also feeds 40. Stage 41 uses saved contrasts and
  support summaries for the results digest.
- Stage 31 uses saved output from 17, which combines raw-liver subsamples
  from 14 and log-liver subsamples from 16. Some model scripts also write
  preliminary figures; the final composites belong to 31 in the DAG.

## Inspect and run

Inspection does not run analyses:

```sh
snakemake --dry-run --cores 1
snakemake --list-rules
```

Run the workflow locally with the configured inputs present:

```sh
snakemake --cores 4
```

`bash src/run_pipeline.sh --dry-run` is a compatibility entry point to the
same Snakefile and inspects without running.

Snakemake skips up-to-date outputs and tracks source and configuration
changes. Avoid launching overlapping runs against the same configured output
directories, and check exit status and expected outputs after completion.

## Optional targets

- Stage 29 writes descriptive summary CSVs (under `paths.cross_cohort`) used
  downstream, including by stage 37.
- Stage 24 produces the combined outcomes summary figure under `all`.
- Optional diagram target: `snakemake diagrams --cores 1` runs stages 25-26.
