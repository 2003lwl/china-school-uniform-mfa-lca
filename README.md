# Used school uniforms in mainland China: dynamic MFA and LCA

Research data and reproducible Python calculations for the analysis of potential
used-school-uniform generation and carbon mitigation in mainland China, 2020–2035.
The release follows the manuscript and Supplementary Materials revised on 17 December 2026.

## Reproduce the analysis

Use Python 3.10 or newer. All calculations use the Python standard library.
From the repository root, run:

```bash
python reproduce.py
```

The script writes newly calculated tables and JSON records to `rerun/`, compares
3,861 scientific numeric fields against the archived reference results, and
reports the verification outcome in `rerun/reproduction_verification.json`.
To repeat the calculation, use a new output directory:

```bash
python reproduce.py --output rerun_2
```

## Repository contents

| Location | Description |
| --- | --- |
| `data/education_population.json` | Historical birth counts and education statistics, with row-level sources |
| `data/yearbook_population_2025.json` | Official yearbook population and birth-rate values, revisions and source URLs |
| `data/lcia_factors.json` | Recorded per-kg LCIA factors for five pathways and 18 impact categories, one-factor sensitivity outputs, reference feed and scenario definitions |
| `data/threshold_exports.json` | Four recorded GWP values near the substitution threshold, with source cells and author-supplied parameter mapping |
| `data/source_manifest.json` | Original source identifiers and SHA-256 hashes for traceability |
| `scripts/` | Education-cohort calibration and MFA, retirement breakdown, MFA–LCA coupling, joint sensitivity tests and pathway-result verification |
| `results/` | Selected analysis tables and numerical reference values |

Historical population and education figures come from the National Bureau of
Statistics of China and the Ministry of Education. The input records include
the specific source URLs and reconciliation notes. The LCIA values were extracted
from the underlying characterization and sensitivity workbooks, with their source
sheet and cell positions preserved. The four near-threshold exports correspond to
the mapping documented by the authors on 23 November 2026. Original source names
are recorded in the manifest for traceability.

## Key result tables

| Table in `results/` | Contents |
| --- | --- |
| `annual_education.csv` | Annual education cohorts |
| `annual_mfa.csv` | Annual generation and material composition |
| `retirement_nodes_and_per_student.csv` | Retirement-event masses and per-student generation (Supplementary Table S5a) |
| `holdout_metrics.csv`, `rolling_metrics.csv` | Forecast validation metrics |
| `scenario_totals.csv` | Current cumulative GWP and reductions relative to S0 |
| `annual_scenario_pathways.csv` | Annual scenario mass and pathway-level GWP |
| `scenario_sensitivity.csv` | National GWP under one-factor sensitivity settings |
| `cumulative_18_impacts.csv` | Cumulative characterized impacts |
| `configuration_delay.csv`, `substitution_grid.csv` | Joint configuration, retirement timing and substitution tests |
| `near_threshold_cases.csv`, `pathway_export_comparison.csv` | Near-threshold pathway and scenario comparisons |
| `reference_results.json` | Independent full-precision numerical reference for verification |
| `verification_summary.json` | Result of the release verification |

## Units and scenario definitions

- Population, admissions, enrollment and graduation counts are in units of
  10,000 people. In the education tables, `p`, `j` and `h` denote primary,
  junior secondary and general senior secondary school, respectively.
- MFA mass and national scenario GWP are expressed in 10,000 metric tonnes
  and 10,000 tonnes CO2-eq, respectively. `P` denotes scheduled retirement-event
  counts, `N` enrollment, `A` scheduled retirement mass, `U` supplementary
  retirement mass and `W` total potential generation. `r` is the circular
  utilization proportion and `beta_*` denotes the overall pathway shares.
- Unit-process GWP factors are in kg CO2-eq per kg of used school uniforms.
  The 18-impact table uses the respective ReCiPe 2016 Midpoint (H) category units.
  MAPE, WAPE and fields ending in `fraction` are decimal proportions.
- S0 holds circular utilization at 20%. S1 increases it from 20% in 2020
  to 30% in 2030 and then holds it constant. S2 follows the S1 trajectory
  with a 40% reuse and 60% mechanical-recycling split within circular flows.
  S3 adopts the same split and increases circular utilization to 32%, 34%,
  36%, 38% and 40% in 2031–2035. All four current scenarios assign zero mass
  to chemical recycling.
- The configuration and retirement-delay tests use 2021–2035. Other national
  scenarios cover 2020–2035. Historical inputs and reference values are retained
  for verification of the prior calculations. Historical S3 used a different
  circular-path allocation.

## Reproduction scope

The workflow reproduces education-cohort forecasting, potential generation,
scenario-weighted LCIA results, and deterministic sensitivity and threshold
analyses using recorded pathway factors and the fixed 2026 reference feed
composition. Full background inventory reconstruction requires the corresponding
LCA model and background database. The chemical-recycling pathway data are
retained for the unit-process comparison. Its simplified inventory draws on
Peng et al. (2023), [Nature Communications 14, 3249](https://doi.org/10.1038/s41467-023-38998-1).
The PET-equivalent avoided mass is 0.5671 times the specified yield per kg of
reference feed. The residual transport adjustment uses the modelled remaining
mass, with fixed electricity and reagent inputs. The 2023 national textile-waste
benchmark is sourced from Ma (2025), slide 5 of the
[WTO TESSD presentation](https://www.wto.org/english/tratop_e/tessd_e/09_circ_economy_presentation_by_china.pdf).
It is used for scale comparison.
