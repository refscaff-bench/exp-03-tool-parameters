# RefScaff-Bench Experiment 03: Algorithmic Hyperparameters and N-Gap Padding Sensitivity

This repository separates two drivers of reference-guided bacterial scaffolding performance across 13 Classes and 9 Phyla: algorithmic hyperparameters (Part A: `156` new runs paired with `78` frozen `exp-02` `K05_DEFAULT` baselines, `234` master rows) and post-processing N-gap standardization (Part B: `85` unmodified native scaffolds evaluated across `[native, 100, 500, 1000, 5000, 15000] bp`, `680` `QUAST v5.3.0` rows, plus a `98`-file native `N`-run length audit). All scaffolding and evaluation jobs run inside the frozen `core-framework v1.0.1` container (`MeDuSa v1.6`, `Multi-CSAR`, `Ragout v2.3`, `QUAST v5.3.0`).

Project page: https://refscaff-bench.github.io/projects/exp-03/ | Documentation: https://refscaff-bench.github.io/docs/experiments/exp_03_tool_parameters.html | Core pipeline: https://github.com/refscaff-bench/core-framework | Related benchmarks: `exp-01` (Software `https://doi.org/10.5281/zenodo.25602852`, Dataset `https://doi.org/10.5281/zenodo.25603106`), `exp-02` (Software `https://doi.org/10.5281/zenodo.25632940`, Dataset `https://doi.org/10.5281/zenodo.25633190`)

## Repository layout

```text
exp-03-tool-parameters/
├── CITATION.cff                                       # CFF 1.2.0 citation metadata (v1.0.0)
├── LICENSE                                            # MIT License
├── README.md                                          # Experimental matrix, tables, figures, reproduction guide
├── config/
│   ├── partA_medusa_same/                             # 3 SAME_SP MeDuSa OFAT conditions (39 jobs)
│   ├── partA_multicsar_same/                          # 2 SAME_SP Multi-CSAR OFAT conditions (26 jobs)
│   ├── partA_multicsar_diff/                          # 1 DIFF_SP Multi-CSAR --pro rescue condition (13 jobs)
│   ├── partA_ragout_same/                             # 4 SAME_SP Ragout OFAT conditions (52 jobs)
│   ├── partA_ragout_diff/                             # 2 DIFF_SP Ragout rescue conditions (26 jobs)
│   ├── samples_same_sp.tsv                            # 13 SAME_SP sample manifest
│   ├── samples_diff_sp.tsv                            # 13 DIFF_SP sample manifest
│   └── samples_smoke_1class.tsv                       # 1-Class smoke manifest
├── docs/
│   └── METHODOLOGY.md                                 # OFAT design, exclusions, Part B protocol, statistics
├── notebooks/
│   ├── 01_partA_hyperparameter_ablations_and_rescue.ipynb
│   └── 02_partB_gap_padding_and_quast_audit.ipynb
├── results/
│   ├── provenance.json                                # SHA-256 manifest, container/tool versions, audit counts
│   ├── partA_*/summary_tables/                        # Per-suite core-framework QUAST and failure tables
│   ├── partB_gap_padding/summary_tables/              # Raw 680-row Part B QUAST table
│   ├── summary_tables/                                # Master tables, stats TSVs, integrity & gap-length audits
│   └── figures/                                       # Publication PDF and 300 DPI PNG figures (fig01-fig06)
└── scripts/
    ├── stage_exp03_inputs.py                          # Read-only SHA-256-verified hardlink staging from exp-02
    ├── prepare_partA_configs.py                       # Generates and validates Part A YAML configs
    ├── run_exp03_partA_udocker.sh                     # Portable udocker launcher for Part A suites
    ├── run_exp03_partB_udocker.sh                     # Portable udocker launcher for Part B gap sweep
    ├── run_partB_gap_padding.py                       # Exact-paired clean_fasta.py + 8-label QUAST pipeline
    ├── audit_and_aggregate_exp03.py                   # 36 integrity checks, NOOP audit, master & gap tables
    ├── run_exp03_statistics.py                        # Paired Wilcoxon, Holm, Friedman/Kendall's W inference
    ├── generate_exp03_figures.py                      # Generates fig01-fig06.{pdf,png}
    ├── generate_provenance.py                         # Writes results/provenance.json
    └── monitor_exp03.py                               # Live progress monitor for HPC runs
```

## Experimental matrix

| Stage | Scope | Volume | Integrity / notes |
| :--- | :--- | :--- | :--- |
| Part A1 (`SAME_SP` OFAT) | 9 non-default conditions across MeDuSa (`3`), Multi-CSAR (`2`), Ragout (`4`) × 13 Classes | `117` new jobs | `117/117` `SUCCESS`; `0` no-ops, `0` OOMs |
| Part A2 (`DIFF_SP` rescue) | `DIFF_MCSAR_PRO`, `DIFF_RAGOUT_FINE`, `DIFF_RAGOUT_ANINJ` × 13 Classes (`12` true cross-species + *B. melitensis* control) | `39` new jobs | `26` `SUCCESS`, `4` `SILENT_NOOP`, `9` `FAILED_SYNTENY` |
| `exp-02` baseline reuse | Frozen `K05_DEFAULT` runs (`SAME_SP` + `DIFF_SP`, `3` tools × `13` Classes × `2` tiers) | `78` reused rows | Combined master table: `234` rows (`156` new + `78` reused) |
| Part B (N-gap sweep) | `85` unmodified native scaffolds (`72` `K05_DEFAULT` + `13` `MEDUSA_DIST`) × `8` QUAST labels (`Reference`, `Target`, `native`, `100`-`15,000 bp`) | `680` QUAST rows | `0` NaNs; `clean_target_no_ngaps` (`n = 9`) sensitivity included |
| Native `N`-run audit | Contiguous `N`-run length scan (`1-9 bp` vs. `>= 10 bp`) | `98` FASTAs | `13` `Target`, `26` `MeDuSa`, `26` `Multi-CSAR`, `20` `Ragout`, `13` `MEDUSA_DIST` |

All `36/36` automated integrity checks in `results/summary_tables/exp03_integrity_checks.tsv` pass (`0` `exit 137`, `SIGKILL`, `OOM`, `MemoryError`, or timeouts; `569.48 min` cumulative Part A wall time). Cross-run wall-clock differences between `exp-02` and `exp-03` batches are indicative only because of shared-node I/O variance.

## Key findings

### 1. Part A1: Same-species OFAT ablations (`SAME_SP`, `n = 13`, ITT)

Medians from `results/summary_tables/partA_descriptive_summary.tsv`; Holm-adjusted paired Wilcoxon `p_adj` vs. `K05_DEFAULT` from `results/summary_tables/partA_wilcoxon_vs_default.tsv`.

| Scaffolder | Condition | `auNGA_norm` | `Δ` (`p_adj`) | Misassemblies | `Δ` (`p_adj`) | `N's / 100 kbp` | `Δ` (`p_adj`) | Wall (s) |
| :--- | :--- | ---: | :--- | ---: | :--- | ---: | :--- | ---: |
| Target draft | `TARGET_DRAFT` | 0.0756 | — | 1.0 | — | 0.0 | — | — |
| MeDuSa | `K05_DEFAULT` | 0.2013 | ref | 14.0 | ref | 104.0 | ref | 42.0 |
| MeDuSa | `MEDUSA_DIST` (`-d`) | 0.1542 | `-0.0141` (`0.0007`) | 20.0 | `+3.0` (`0.0015`) | 1.3 | `-63.9` (`0.0007`) | 41.3 |
| MeDuSa | `MEDUSA_W2` (`-w2`) | 0.2013 | `0.0000` (`1.00`) | 13.0 | `0.0` (`1.00`) | 104.0 | `0.0` (`0.88`) | 40.8 |
| MeDuSa | `MEDUSA_R20` (`-random 20`) | 0.2013 | `0.0000` (`1.00`) | 14.0 | `0.0` (`1.00`) | 104.0 | `0.0` (`0.88`) | 40.7 |
| Multi-CSAR | `K05_DEFAULT` | 0.3481 | ref | 7.0 | ref | 203.2 | ref | 26.8 |
| Multi-CSAR | `MCSAR_PRO` (`--pro`) | 0.3753 | `+0.0001` (`1.00`) | 7.0 | `+1.0` (`0.84`) | 197.0 | `0.0` (`1.00`) | 94.2 |
| Multi-CSAR | `MCSAR_W` (`--w`) | 0.3480 | `0.0000` (`1.00`) | 8.0 | `0.0` (`0.94`) | 200.1 | `0.0` (`1.00`) | 24.1 |
| Ragout v2.3 | `K05_DEFAULT` | 0.2477 | ref | 5.0 | ref | 3,767.2 | ref | 347.9 |
| Ragout v2.3 | `RAGOUT_FINE` | 0.3311 | `+0.0000` (`0.46`) | 4.0 | `0.0` (`0.94`) | 2,671.4 | `-491.3` (`0.031`) | 319.0 |
| Ragout v2.3 | `RAGOUT_ANINJ` | 0.2477 | `0.0000` (`0.46`) | 5.0 | `0.0` (`1.00`) | 3,883.8 | `0.0` (`0.84`) | 318.4 |
| Ragout v2.3 | `RAGOUT_REFINE` | 0.2477 | `0.0000` (`0.25`) | 5.0 | `0.0` (`1.00`) | 3,767.2 | `0.0` (`0.25`) | 316.4 |
| Ragout v2.3 | `RAGOUT_SOLID` | 0.2380 | `-0.0049` (`0.44`) | 7.0 | `+1.0` (`0.24`) | 5,798.7 | `+983.9` (`0.0059`) | 315.8 |

Cross-tool rankings did not change under tuning on `SAME_SP` (`Multi-CSAR > Ragout > MeDuSa` on `auNGA_norm_itt`; `Ragout > Multi-CSAR > MeDuSa` on `misassemblies_itt`).

### 2. Part A2: Cross-species rescue attempts (`DIFF_SP`, `true_cross_sp_12` primary, ITT)

| Scaffolder | Condition | OK / no-op / fail | `auNGA_norm` | Misassemblies | Genome frac. (%) | `p_adj` highlights vs. `K05_DEFAULT` |
| :--- | :--- | :--- | ---: | ---: | ---: | :--- |
| Multi-CSAR | `K05_DEFAULT` (`--nuc`) | 12 / 0 / 0 | 0.2334 | 18.0 | 96.36 | Reference baseline (`38.1 s`) |
| Multi-CSAR | `DIFF_MCSAR_PRO` (`--pro`) | 12 / 0 / 0 | 0.1509 | 24.0 | 97.54 | GF `+0.69 pp` (`p_adj = 0.0024`), mis. `+9.0` (`p_adj = 0.0049`), wall `138.1 s` (`3.6x`) |
| Ragout v2.3 | `K05_DEFAULT` | 4 / 2 / 6 | 0.0647 | 2.0 | 98.12 | Reference baseline (`481.6 s`) |
| Ragout v2.3 | `DIFF_RAGOUT_FINE` | 7 / 2 / 3 | 0.0678 | 3.0 | 98.12 | `auNGA_norm` `p_adj = 0.50`; `Chlamydiia` and `Mollicutes` rescued to `SILENT_NOOP` |
| Ragout v2.3 | `DIFF_RAGOUT_ANINJ` | 4 / 2 / 6 | 0.0647 | 1.5 | 98.12 | `auNGA_norm` `p_adj = 0.50`; identical `6/12` Sibelia crash count |

In the *Brucella melitensis* clonal-genus control (`99.62%` `DIFF_SP` `fastANI`), `DIFF_MCSAR_PRO` raised `auNGA_norm` from `0.3467` to `0.4572` and lowered misassemblies from `10` to `8` without genome-fraction loss (`99.20%`).

### 3. Part B: Exact-paired N-gap padding sensitivity (`all` subset medians)

| Tier | Tool (`n`) | Metric | `native` | `pad_100` | `pad_500` | `pad_1000` | `pad_5000` | `pad_15000` |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `SAME_SP` | MeDuSa (`13`) | `auNGA_norm` | 0.2013 | 0.2014 | 0.2012 | 0.2011 | 0.2011 | 0.0567 |
| `SAME_SP` | Multi-CSAR (`13`) | `auNGA_norm` | 0.3481 | 0.3481 | 0.3467 | 0.3467 | 0.3467 | 0.0408 |
| `SAME_SP` | Ragout (`13`) | `auNGA_norm` | 0.2477 | **0.4537** | 0.4536 | 0.4536 | 0.4434 | 0.0367 |
| `SAME_SP` | `MEDUSA_DIST` (`13`) | `auNGA_norm` | 0.1542 | 0.1542 | 0.1542 | 0.1542 | 0.1542 | 0.0891 |
| `DIFF_SP` | MeDuSa (`13`) | `auNGA_norm` | 0.0960 | 0.0960 | 0.0960 | 0.0960 | 0.0960 | 0.0498 |
| `DIFF_SP` | Multi-CSAR (`13`) | `auNGA_norm` | 0.3467 | 0.3467 | 0.3466 | 0.3466 | 0.2101 | 0.0380 |
| `DIFF_SP` | Ragout (`7`) | `auNGA_norm` | 0.1188 | 0.1358 | 0.1358 | 0.1358 | 0.1358 | 0.0274 |

Standardizing Ragout `SAME_SP` gaps from `native` to `100 bp` raised `auNGA_norm` on `13/13` Classes (`p_adj = 0.00122`, `r = +1.00`; `clean_target_no_ngaps` `n = 9`: `0.2477 -> 0.4537`, `p_adj = 0.0195`). Moving from `pad_1000` to `pad_5000` swapped `scaffold_gap_loc_mis` into `scaffold_gap_ext_mis` (Multi-CSAR: `loc 35 -> 2`, `ext 17 -> 52`; Ragout: `loc 38 -> 1`, `ext 16 -> 48`). At `pad_15000` (above QUAST's `10,000 bp` `--scaffold-gap-max-size`), every tool carrying `>= 10 bp` gaps collapsed. On `clean_target_no_ngaps` (`n = 9`), `MEDUSA_DIST` stayed constant across all six levels including `pad_15000` (`auNGA_norm = 0.1542`, `misassemblies = 15.0`).

### 4. Native `N`-run length audit (`SAME_SP`, `n = 13` files per group)

| Native source | Total `1-9 bp` runs | Total `>= 10 bp` runs (new) | Median `>= 10 bp` (bp) | Range `>= 10 bp` (bp) | Exact `100 bp` (%) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `Target` | 68 | 177 (`0`) | 233.0 | 10-5,799 | 0.0 |
| `MEDUSA_DIST` (`-d`) | 529 (`+461` new) | 177 (`0`) | 233.0 | 10-5,799 | 0.0 |
| `MeDuSa` (`K05_DEFAULT`) | 68 | 639 (`+462`) | 100.0 | 10-5,799 | 72.3 |
| `Multi-CSAR` (`K05_DEFAULT`) | 63 | 1,115 (`+938`) | 100.0 | 10-5,799 | 84.4 |
| `Ragout` (`K05_DEFAULT`) | 64 | 952 (`+775`) | 774.0 | 10-119,780 | 0.0 |

`MEDUSA_DIST` (`-d`) emits `461` new `1-5 bp` spacers (`0` new `>= 10 bp` runs), bypassing `clean_fasta.py`'s `N{10,}` normalization regex. On `DIFF_SP` (`n = 7`), Ragout `>= 10 bp` runs span `10-206,890 bp` (`median 401.5 bp`, `0.0%` exact `100 bp`).

## Figures

- `fig01_partA1_same_sp_ablations.{pdf,png}`: Paired `SAME_SP` OFAT deltas vs. `exp-02` `K05_DEFAULT` for `auNGA_norm`, extensive misassemblies, and `N's / 100 kbp`.
- `fig02_partA1_pareto_frontier.{pdf,png}`: `SAME_SP` contiguity vs. misassembly Pareto shift with Part B Ragout `native -> pad_100` jump overlay.
- `fig03_partA2_diff_sp_rescue.{pdf,png}`: 13-Class `DIFF_SP` status/`auNGA_norm` matrix and paired `DIFF_MCSAR_PRO` genome-fraction vs. misassembly trade-off.
- `fig04_partB_gap_padding_curves.{pdf,png}`: Exact-paired N-gap padding curves across `[native, 100, 500, 1000, 5000, 15000] bp` with QUAST `1 kb` and `10 kb` thresholds.
- `fig05_partB_gap_misassembly_swap.{pdf,png}`: `scaffold_gap_loc_mis` vs. `scaffold_gap_ext_mis` reclassification swap and `clean_target_no_ngaps` (`n = 9`) sensitivity.
- `fig06_native_gap_length_audit.{pdf,png}`: Native `N`-run counts (`1-9 bp` vs. `>= 10 bp`) and log10 length spans across all `98` audited FASTAs.

![Figure 1: Part A1 SAME_SP OFAT ablations](results/figures/fig01_partA1_same_sp_ablations.png)

![Figure 2: SAME_SP Pareto frontier and Ragout pad_100 shift](results/figures/fig02_partA1_pareto_frontier.png)

![Figure 3: Part A2 DIFF_SP rescue matrix and Multi-CSAR --pro trade-off](results/figures/fig03_partA2_diff_sp_rescue.png)

![Figure 4: Part B N-gap padding sensitivity curves](results/figures/fig04_partB_gap_padding_curves.png)

![Figure 5: QUAST gap-misassembly swap and clean-target sensitivity](results/figures/fig05_partB_gap_misassembly_swap.png)

![Figure 6: Native N-run length audit](results/figures/fig06_native_gap_length_audit.png)

## Reproducing the workflow

1. Stage read-only inputs from `exp-02-phylogenetic-distance` and validate Part A configs:

```bash
python3 scripts/stage_exp03_inputs.py
python3 scripts/prepare_partA_configs.py
```

2. Run Part A (`156` jobs) and Part B (`85` pairs × `8` labels) inside `core-framework:1.0.1` via `udocker` (override storage locations via `UDOCKER_DIR`, `TMPDIR`, and `EXP02_WORK_DIR` if needed):

```bash
bash scripts/run_exp03_partA_udocker.sh --suite all --mode prod --cores 8
bash scripts/run_exp03_partB_udocker.sh --mode prod --include-medusa-dist --cores 8
```

3. Aggregate audit tables, compute statistics, generate figures, execute notebooks, and write provenance:

```bash
python3 scripts/audit_and_aggregate_exp03.py
python3 scripts/run_exp03_statistics.py
python3 scripts/generate_exp03_figures.py
jupyter nbconvert --to notebook --execute --inplace notebooks/01_partA_hyperparameter_ablations_and_rescue.ipynb
jupyter nbconvert --to notebook --execute --inplace notebooks/02_partB_gap_padding_and_quast_audit.ipynb
python3 scripts/generate_provenance.py
```

## Data availability and citation

Source code for release `v1.0.0` is licensed under the MIT License (`LICENSE`). Citation metadata is in `CITATION.cff`.

- Software archive (Zenodo `v1.0.0`): pending release minting via GitHub-Zenodo integration (`https://github.com/refscaff-bench/exp-03-tool-parameters`).
- Dataset archive (Zenodo `v1.0.0`): pending release minting (`exp-03-tool-parameters-dataset-v1.0.0.tar.gz`, standardized Part A scaffolds, QUAST reports, and summary tables).
- File-level SHA-256 checksums, container tag, library versions, and design counts are recorded in `results/provenance.json`.

Raw sequences (`data/`), logs (`logs/`), smoke artifacts (`config/smoke/`, `results/smoke/`), per-job scaffolding workdirs (`results/*/work/`), per-sample plots (`results/*/plots/`), HTML reports (`results/*/report/`), and host-tagged execution provenance (`results/*/provenance/`) are excluded via `.gitignore`.

## External dependencies

- `Python >= 3.11` (`pandas`, `numpy`, `scipy`, `matplotlib`, `pyyaml`, `jsonschema`, `jupyter`, `nbconvert`)
- `udocker` (or Docker/Singularity) with `ghcr.io/refscaff-bench/core-framework:1.0.1` (`MeDuSa v1.6`, `Multi-CSAR`, `Ragout v2.3`, `QUAST v5.3.0`)
