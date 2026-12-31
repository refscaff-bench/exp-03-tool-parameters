# Methodology: RefScaff-Bench Experiment 03 (`exp-03-tool-parameters`)

**Author:** Sina Berk Golech  
**Advisor:** Prof. Dr. Alexey Gurevich  
**Institution:** Center for Bioinformatics, Saarland University  
**Core framework:** `ghcr.io/refscaff-bench/core-framework:1.0.1`  
**Release:** `v1.0.0` (MIT License)

---

## 1. Research questions and experimental architecture

Experiment 02 (`exp-02-phylogenetic-distance`) established that default reference-guided scaffolding breaks down across species boundaries: Ragout v2.3 crashed in Sibelia on `6/13` `DIFF_SP` panels and returned unchanged outputs on `2/13` more, Multi-CSAR `--nuc` lost genome fraction in `12/12` true cross-species Classes, and misassemblies rose with draft fragmentation. Those findings came from default tool parameters and native gap lengths.

Experiment 03 separates two distinct sources of variation using a two-part design:

- **Part A (algorithmic hyperparameters):** One-factor-at-a-time (OFAT) parameter ablations on `SAME_SP` (`Part A1`: `9` conditions × `13` Classes = `117` new jobs) and targeted cross-species rescue attempts on `DIFF_SP` (`Part A2`: `3` conditions × `13` Classes = `39` new jobs), totaling `156` new scaffolding jobs paired against the `78` frozen `exp-02` `K05_DEFAULT` baselines (`234` rows in `results/summary_tables/partA_master_results.tsv`).
- **Part B (post-processing N-gap standardization):** Exact-paired N-gap padding sweep across `[native, 100, 500, 1000, 5000, 15000] bp` applied directly to `85` unmodified native standardized scaffolds (`72` successful `exp-02` `K05_DEFAULT` outputs + `13` `SAME_SP` `MEDUSA_DIST` outputs), evaluated in a single 8-label `QUAST v5.3.0` run per scaffold pair (`680` rows in `results/summary_tables/partB_master_results.tsv`), paired with a native `N`-run length audit of `98` FASTA files (`results/summary_tables/gap_length_audit.tsv`).

Primary questions:

1. On same-species panels (`SAME_SP`), do non-default scaffolder flags materially shift contiguity (`auNGA_norm`), extensive misassemblies, genome fraction, N-density, or cross-tool ranking relative to `exp-02` defaults?
2. On cross-species panels (`DIFF_SP`), can Multi-CSAR `--pro` recover silent contig deletion, and can finer Ragout synteny block schedules or `skani` neighbor-joining trees prevent Sibelia failures?
3. How much of the observed contiguity and misassembly difference between tools originates from native N-gap lengths interacting with `clean_fasta.py` standardization and QUAST v5.3.0 gap thresholds rather than from scaffolder ordering algorithms?

---

## 2. Shared cohort, staged panels, and provenance parity

`exp-03` reuses the exact 13 bacterial draft-to-ground-truth isolate upgrade pairs and locked `k = 5` `SAME_SP` and `DIFF_SP` reference panels from `exp-02-phylogenetic-distance`:

- **Target cohort:** 13 Classes across 9 Phyla (`17-314` draft sequences, `0.86-5.06 Mbp`, length ratio `[0.85, 1.15]`, draft-vs-truth `skani` ANI `99.97%-100.00%`).
- **Reference panels:** `26` panels × `5` complete/chromosome GenBank assemblies (`130` `.fna` files), previously screened with 4-key anti-leakage hold-out (`0/130` leaks).
- **`true_cross_sp_12` vs. clonal-genus control:** Twelve `DIFF_SP` panels satisfy `< 95%` `fastANI` (`76.9%-91.7%` ANI, `2.6%-81.8%` Aligned Fraction). *Brucella melitensis* (`Alphaproteobacteria`) remains in the cohort as a clonal-genus control (`99.62%` `DIFF_SP` `fastANI`, `98.44%` AF) to distinguish taxonomic label splits from sequence divergence.
- **Staging:** `scripts/stage_exp03_inputs.py` hardlinks all `26` target FASTAs and `130` reference FASTAs read-only from `exp-02` into `data/` (ignored by Git) and verifies SHA-256 checksums against `exp-02`'s `verified_13_targets.tsv`.

---

## 3. Part A OFAT design, exclusions, and baseline reuse

### 3.1 Isolated suite configurations

To isolate memory and Snakemake state per tool and tier, `scripts/prepare_partA_configs.py` generates five standalone YAML configs validated strictly against `core-framework/config/schema.json` using `jsonschema`:

| Suite | Tier | Scaffolder | Condition ID | Parameter changed vs. `K05_DEFAULT` | Jobs |
| :--- | :--- | :--- | :--- | :--- | ---: |
| `partA_medusa_same` | `SAME_SP` | MeDuSa v1.6 | `MEDUSA_DIST` | `distance_estimation: true` (`-d`) | 13 |
| `partA_medusa_same` | `SAME_SP` | MeDuSa v1.6 | `MEDUSA_W2` | `weighting_w2: true` (`-w2`) | 13 |
| `partA_medusa_same` | `SAME_SP` | MeDuSa v1.6 | `MEDUSA_R20` | `random_rounds: 20` (`-random 20`) | 13 |
| `partA_multicsar_same` | `SAME_SP` | Multi-CSAR | `MCSAR_W` | `weighting: true` (`--w`) | 13 |
| `partA_multicsar_same` | `SAME_SP` | Multi-CSAR | `MCSAR_PRO` | `aligner: pro` (`--pro`) | 13 |
| `partA_multicsar_diff` | `DIFF_SP` | Multi-CSAR | `DIFF_MCSAR_PRO` | `aligner: pro` (`--pro`) | 13 |
| `partA_ragout_same` | `SAME_SP` | Ragout v2.3 | `RAGOUT_ANINJ` | `tree_mode: auto_ani_nj` (`skani` NJ tree) | 13 |
| `partA_ragout_same` | `SAME_SP` | Ragout v2.3 | `RAGOUT_FINE` | `synteny_blocks_schedule: [[500, 100, 50], [200, 50, 20]]` | 13 |
| `partA_ragout_same` | `SAME_SP` | Ragout v2.3 | `RAGOUT_REFINE` | `refine: true` | 13 |
| `partA_ragout_same` | `SAME_SP` | Ragout v2.3 | `RAGOUT_SOLID` | `solid_scaffolds: true` | 13 |
| `partA_ragout_diff` | `DIFF_SP` | Ragout v2.3 | `DIFF_RAGOUT_FINE` | `synteny_blocks_schedule: [[500, 100, 50], [200, 50, 20]]` | 13 |
| `partA_ragout_diff` | `DIFF_SP` | Ragout v2.3 | `DIFF_RAGOUT_ANINJ` | `tree_mode: auto_ani_nj` (`skani` NJ tree) | 13 |

All Part A conditions preserve `panel_top_k: 5`, `standardization.gap_padding_mode: native`, and `ragout_params.include_unplaced: true`, matching `exp-02` `K05_DEFAULT`.

### 3.2 Intentional exclusions

- **No full combinatorial grid:** Crossing every tool flag across both tiers would inflate compute without clear biological hypotheses and increase multiple-testing dilution at `n = 12` to `n = 13`.
- **No Ragout `--repeats` flag:** Bacterial genomes hold compact rRNA and mobile-element repeats; masking repeat-flanking synteny blocks under default resolution risks disconnecting chromosome backbones and confounding contiguity comparisons.
- **No MeDuSa sweeps on `DIFF_SP`:** `exp-02` showed MeDuSa already lost contiguity across species boundaries due to sparse MUMmer `nucmer` anchors, and `MEDUSA_DIST` degraded performance even on `SAME_SP` (`0/13` improved).
- **No Multi-CSAR `--w` (`MCSAR_W`) on `DIFF_SP`:** On `SAME_SP`, weighting produced negligible change relative to unweighted `--nuc` (`median Δ auNGA_norm = 0.0000`, `7/13` exact ties). `DIFF_SP` testing focused on `--pro`, which addresses nucleotide alignment dropout directly.
- **No Ragout `refine` or `solid_scaffolds` on `DIFF_SP`:** Neither flag improved `SAME_SP` median contiguity or targets Sibelia synteny decomposition crashes.

### 3.3 Baseline reuse, stochasticity, and runtime caveats

All `78` `K05_DEFAULT` rows come directly from the frozen `exp-02` benchmark without re-execution under the same container image (`core-framework:1.0.1`). Two interpretation caveats apply:

1. **MeDuSa internal stochasticity:** MeDuSa runs randomized path-ordering rounds (`-random 5` in `K05_DEFAULT`, `MEDUSA_DIST`, and `MEDUSA_W2`; `-random 20` in `MEDUSA_R20`). Small non-zero differences on individual genomes between `K05_DEFAULT` and `MEDUSA_R20` or `MEDUSA_W2` can arise from path-selection variance rather than deterministic parameter effects. Non-parametric paired tests across all 13 Classes (`MEDUSA_R20` `p_adj = 1.0`, `MEDUSA_W2` `p_adj = 1.0`) reflect this dispersion.
2. **Cross-run wall-clock runtimes are indicative only:** `exp-02` and `exp-03` executed in separate batch runs. Minor systematic differences in measured `wall_seconds` (for example, `Medusa` `K05_DEFAULT` median `41.97 s` vs. `40.66-41.26 s` in `exp-03`, and `Ragout` `K05_DEFAULT` `347.90 s` vs. `315.75-318.96 s` in `exp-03`, despite identical or heavier work) reflect shared-node disk I/O and scheduling variance. Within-suite runtime ratios (such as `MCSAR_PRO` vs. `K05_DEFAULT`: `3.5x` on `SAME_SP`, `3.6x` on `DIFF_SP`) capture algorithmic cost.

---

## 4. Failure auditing, ITT vs. available-case reporting, and `SILENT_NOOP` detection

`scripts/audit_and_aggregate_exp03.py` enforces 36 automated integrity checks (`results/summary_tables/exp03_integrity_checks.tsv`, `36/36` passing): zero `exit 137`, `SIGKILL`, `OOM`, `MemoryError`, `bad_alloc`, timeout, or rule errors in either Part A or Part B production logs; exact per-suite row counts (`39 + 26 + 13 + 52 + 26 = 156`); zero `SUCCESS` jobs missing a QUAST row; and zero failed jobs carrying an unexpected QUAST row.

Each Part A job receives one of four audit classifications:

- **`SUCCESS`:** Completed with modified assembly output.
- **`SILENT_NOOP`:** Exited `0` and passed QUAST, yet matched the unscaffolded `Target` draft on all three primary summary metrics (`contigs`, `auNGA_norm` within `1e-9`, and `misassemblies`).
- **`FAILED_SYNTENY`:** Exited non-zero due to Sibelia synteny-block decomposition failure.
- **`FAILED_OOM` / `FAILED_OTHER`:** Out-of-memory kill or other execution error (`0` occurrences across all `156` jobs).

The audit cross-checks `noop_metric_rule` against exact sequence-multiset SHA-256 identity (`noop_seq_identical`) and contig length-multiset identity (`noop_len_multiset_identical`). Across `156` Part A jobs, `noop_metric_rule` and `noop_seq_identical` agreed on `154/156` jobs. On the remaining `2` jobs (`DIFF_RAGOUT_ANINJ` on `Bacilli` and `Bacteroidia`), sequence headers or bases differed slightly (`noop_seq_identical = False`) while contig counts (`25` and `241`), complete length multisets (`noop_len_multiset_identical = True`), and all three QUAST metrics matched `Target` identically; both jobs are flagged `SILENT_NOOP` and recorded explicitly in `results/summary_tables/partA_failure_audit.tsv`.

For downstream statistical comparisons on `DIFF_SP`, where Ragout has failed runs, the benchmark reports both modes side by side:

- **Intention-to-treat (ITT, primary):** Failed runs fall back to the unscaffolded `Target` baseline metrics, measuring expected end-to-end utility across all attempted genomes.
- **Available-case (complete-case, secondary):** Restricts comparisons to the subset of Classes where both default and tuned runs succeeded (`n = 6` on `true_cross_sp_12`; `n = 7` on `all_13`), measuring conditional performance without crash dilution.

---

## 5. Part B exact-paired N-gap padding protocol

### 5.1 Experimental setup and QUAST boundary mechanics

`scripts/run_partB_gap_padding.py` runs inside `refscaff-core-v1-0-1` across all `85` successful standardized scaffolds (`72` from `exp-02` `K05_DEFAULT` plus `13` from `exp-03` `SAME_SP` `MEDUSA_DIST`). For each `(sample_id, source_tool)` pair:

1. Five fixed-gap FASTAs (`pad_100`, `pad_500`, `pad_1000`, `pad_5000`, `pad_15000`) are generated by running `/opt/refscaff-bench/scripts/clean_fasta.py` with `fixed_gap_bp` set to `[100, 500, 1000, 5000, 15000]`. Each run reads directly from the **unmodified `native` FASTA** rather than chaining edits across gap sizes.
2. One multi-label `QUAST v5.3.0` invocation evaluates all 8 assemblies simultaneously against the isolate ground truth: `--labels Reference,Target,native,pad_100,pad_500,pad_1000,pad_5000,pad_15000`.
3. `auNGA_norm` is normalized as `auNGA / auNGA(Reference)` within each paired report. All `85 × 8 = 680` rows are stored in `results/summary_tables/partB_master_results.tsv`.

Two default `QUAST v5.3.0` thresholds govern the response curve:

- **`--extensive-mis-size 1000` (1,000 bp):** Separates local scaffold-gap misassemblies (`scaffold_gap_loc_mis`, gap discrepancy `<= 1,000 bp`) from extensive scaffold-gap misassemblies (`scaffold_gap_ext_mis`, discrepancy `1,000-10,000 bp`).
- **`--scaffold-gap-max-size 10000` (10,000 bp):** Upper bound for classifying an inaccurate gap as a scaffold-gap discrepancy rather than splitting the alignment and counting a regular extensive misassembly.

When fixed gaps grow from `1,000 bp` to `5,000 bp`, total contiguity and extensive misassemblies remain nearly unchanged while counts swap internally from `scaffold_gap_loc_mis` to `scaffold_gap_ext_mis` (for example, `SAME_SP` Multi-CSAR shifts from `loc = 35, ext = 17` at `pad_1000` to `loc = 2, ext = 52` at `pad_5000`). Once fixed gaps reach `15,000 bp` (above `10,000 bp`), QUAST ceases treating them as bounded scaffold gaps, splits alignments across the gap, drops `auNGA_norm` sharply, and surges regular extensive misassemblies across all tools.

### 5.2 Pre-existing target N-gap sensitivity (`clean_target_no_ngaps`, `n = 9`)

`clean_fasta.py` standardizes every contiguous run matching `N{10,}` (length `>= 10 bp`), including gaps inherited from the input draft genome. Four target drafts (`Actinomycetes`, `Bacteroidia`, `Fusobacteriia`, and `Mollicutes`) contain `177` pre-existing `>= 10 bp` N-runs, whereas the other nine (`clean_target_no_ngaps`: `Alphaproteobacteria`, `Bacilli`, `Betaproteobacteria`, `Chlamydiia`, `Clostridia`, `Epsilonproteobacteria`, `Flavobacteriia`, `Gammaproteobacteria`, `Leptospiria`) contain `0` pre-existing `>= 10 bp` runs.

Every Part B descriptive and hypothesis test runs on both `all` (`n = 13` for MeDuSa, Multi-CSAR, `MEDUSA_DIST`, and `SAME_SP` Ragout; `n = 7` for `DIFF_SP` Ragout) and `clean_target_no_ngaps` (`n = 9`; `n = 5` for `DIFF_SP` Ragout). On `clean_target_no_ngaps`, Ragout's `SAME_SP` `native -> pad_100` jump stays identical (`0.2477 -> 0.4537`, `p_adj = 0.0195`), and `MEDUSA_DIST` remains completely invariant across all six gap lengths including `pad_15000` (`auNGA_norm = 0.1542`, `misassemblies = 15.0`). Thus, the small movement of `MEDUSA_DIST` at `pad_15000` in `all (n = 13)` comes solely from pre-existing draft gaps in the four N-containing targets.

---

## 6. Mechanistic audit of native `N`-run lengths (`MEDUSA_DIST` bypass)

`scripts/audit_and_aggregate_exp03.py` scans every contiguous `N` run in `98` native FASTAs (`13` `Target`, `26` `MeDuSa`, `26` `Multi-CSAR`, `20` successful `Ragout`, `13` `MEDUSA_DIST`) and splits counts into `1-9 bp` (below `clean_fasta.py`'s `N{10,}` regex) vs. `>= 10 bp` (standardized by `clean_fasta.py`), separating target-inherited runs from newly introduced runs (`results/summary_tables/gap_length_audit.tsv`).

Summary on `SAME_SP` (`n = 13` files per group):

| Native source | Total `1-9 bp` runs | Total `>= 10 bp` runs (new) | Median `>= 10 bp` length (bp) | Range `>= 10 bp` (bp) | Exact `100 bp` (%) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `Target` | 68 | 177 (0) | 233.0 | 10-5,799 | 0.0 |
| `MEDUSA_DIST` (`-d`) | 529 (`+461` new) | 177 (0) | 233.0 | 10-5,799 | 0.0 |
| `MeDuSa` (`K05_DEFAULT`) | 68 | 639 (`+462`) | 100.0 | 10-5,799 | 72.3 |
| `Multi-CSAR` (`K05_DEFAULT`) | 63 | 1,115 (`+938`) | 100.0 | 10-5,799 | 84.4 |
| `Ragout` (`K05_DEFAULT`) | 64 | 952 (`+775`) | 774.0 | 10-119,780 | 0.0 |

Two mechanisms explain the dominant effects observed in `exp-03`:

1. **Why `MEDUSA_DIST` hurts `13/13` `SAME_SP` Classes and bypasses standardization:** MeDuSa's distance-estimation flag (`-d`) replaces default `100 bp` joins with short `1-5 bp` `N` spacers (`461` newly inserted runs; `0` newly introduced `>= 10 bp` runs). Those `1-5 bp` spacers both fall below `clean_fasta.py`'s `N{10,}` pattern and eliminate the `100 bp` buffer that absorbs minor terminal contig overlaps or flank mismatches under `K05_DEFAULT`. As a result, QUAST splits alignments or counts extensive misassemblies at joins that passed under `K05_DEFAULT`, driving `auNGA_norm` down across `13/13` Classes (`median Δ = -0.0141`, `p_adj = 0.00073`, `r = -1.00`), increasing misassemblies in `12/13` Classes (`median Δ = +3.0`, `p_adj = 0.00147`, `r = +1.00`), and dropping `N's / 100 kbp` (`median Δ = -63.93`, `p_adj = 0.00073`).
2. **Why Ragout jumps from `0.2477` to `0.4537` at `pad_100`:** Under `SAME_SP`, `72.3%` of MeDuSa's `>= 10 bp` runs and `84.4%` of Multi-CSAR's are already exactly `100 bp`. By contrast, `0.0%` of Ragout's `952` `SAME_SP` (and `236` `DIFF_SP`) `>= 10 bp` runs are `100 bp`; Ragout estimates multi-kilobase synteny gaps reaching `119,780 bp` (`SAME_SP`, median `774 bp`) and `206,890 bp` (`DIFF_SP`, median `401.5 bp`). Standardizing those gaps down to `100 bp` pulls them below QUAST's `10,000 bp` `--scaffold-gap-max-size` ceiling and raises Ragout's `SAME_SP` `auNGA_norm` on `13/13` Classes (`0.2477 -> 0.4537`, `p_adj = 0.00122`, `r = +1.00`) while reducing extensive misassemblies (`5.0 -> 4.0`, `p_adj = 0.03125`, `r = -1.00`).

---

## 7. Statistical framework

`scripts/run_exp03_statistics.py` runs paired non-parametric inference with `scipy.stats`:

- **Primary vs. sensitivity cohorts:** Part A1 (`SAME_SP`) uses `all_13` as primary (`true_cross_sp_12` sensitivity). Part A2 (`DIFF_SP`) uses `true_cross_sp_12` as primary (`all_13` sensitivity, keeping *B. melitensis* separate). Part B uses `all` (`n = 13`; Ragout `DIFF_SP` `n = 7`) and `clean_target_no_ngaps` (`n = 9`; Ragout `DIFF_SP` `n = 5`).
- **Paired comparisons:** Two-sided Wilcoxon signed-rank tests (`zero_method="wilcox"`) compare each tuned condition against `K05_DEFAULT` (Part A) or each gap padding level against `native` and `pad_100` (Part B), paired with matched-pairs rank-biserial correlation (`r_rb`) as effect size.
- **Multiplicity control:** Holm-Bonferroni step-down adjustment (`p_adj_holm`) within each tool × metric × subset family (Part A) and within each reference-level × tool × metric × subset family (Part B).
- **Omnibus and rank stability:** Friedman chi-square tests with Kendall's `W` assess within-tool condition heterogeneity and cross-tool rank stability (`Multi-CSAR > Ragout > MeDuSa` on contiguity; `Ragout > Multi-CSAR > MeDuSa` on misassemblies), summarized alongside Kendall's `tau` against default rankings.

---

## 8. References

1. Bosi, E., Donati, B., Galardini, M., Brunetti, S., Sagot, M.-F., Lio, P., Crescenzi, P., Fani, R., & Fondi, M. (2015). MeDuSa: a multi-draft based scaffolder. *Bioinformatics*, 31(15):2443-2451. https://doi.org/10.1093/bioinformatics/btv171
2. Chen, K.-T., Shen, H.-T., & Lu, C. L. (2018). Multi-CSAR: a multiple reference-based contig scaffolder using algebraic rearrangements. *BMC Systems Biology*, 12(Suppl 9):139. https://doi.org/10.1186/s12918-018-0654-y
3. Gurevich, A., Saveliev, V., Vyahhi, N., & Tesler, G. (2013). QUAST: quality assessment tool for genome assemblies. *Bioinformatics*, 29(8):1072-1075. https://doi.org/10.1093/bioinformatics/btt086
4. Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2):65-70.
5. Jain, C., Rodriguez-R, L. M., Phillippy, A. M., Konstantinidis, K. T., & Aluru, S. (2018). High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries. *Nature Communications*, 9(1):5114. https://doi.org/10.1038/s41467-018-07641-9
6. Kolmogorov, M., Armstrong, J., Raney, B. J., Streeter, I., Dunn, M., Yang, F., Odom, D., Flicek, P., Keane, T. M., Thybert, D., Paten, B., & Pham, S. (2018). Chromosome assembly of large and complex genomes using multiple references. *Genome Research*, 28(11):1720-1732. https://doi.org/10.1101/gr.236273.118
7. Mikheenko, A., Prjibelski, A., Saveliev, V., Antipov, D., & Gurevich, A. (2018). Versatile genome assembly evaluation with QUAST-LG. *Bioinformatics*, 34(13):i142-i150. https://doi.org/10.1093/bioinformatics/bty266
8. Shaw, J., & Yu, Y. W. (2023). Fast and robust metagenomic sequence comparison through sparse chaining with skani. *Nature Methods*, 20(11):1661-1665. https://doi.org/10.1038/s41592-023-02018-3
