# Online Resource 2 (ESM_2.zip) — Reproducible Code and Input Archive

- **Article title**: Protein-anchored antagonistic pleiotropy in the human plasma proteome: phenome-wide cis-Mendelian randomization, colocalization and external replication
- **Journal**: Human Genetics
- **Author**: Shengyao Zheng (sole author and corresponding author)
- **Affiliation**: School of Public Health, Anhui Medical University, Hefei 230032, Anhui, China
- **E-mail**: 15357702870@163.com
- **ORCID**: 0009-0003-0271-2909
- **Public code repository**: https://github.com/ShengyaoZheng/protein-anchored-antagonistic-pleiotropy

This archive accompanies the manuscript submitted to the *Human Genetics* Collection "Genetic epidemiology in the era of biobanks and multi-omics: study designs, methods, and translation". It contains all Python and R scripts, SNP-level input snapshots, LD dosage snapshots, archived upstream ledgers and the shell driver needed to regenerate the manuscript's primary screen statistics, downstream deep-panel analyses, stratification, supplementary workbook (`ESM_1.xlsx`) and all six main figures without network access.

---

## 1. Quick start (offline, from an empty output folder)

Requirements (exact reference versions pinned in `requirements.txt`, `environment.yml` and `r_requirements.txt`):
- Python 3.12 (reference: 3.12.11) with `numpy==2.5.4`, `pandas==2.3.3`, `scipy==1.17.1`, `openpyxl==3.1.5`, `pysam==0.24.1`, `pyliftover==0.4.1`, `matplotlib==3.11.0` and `pillow==13.0.0` (Pillow is imported as `PIL` by figure scripts). `pysam` is required by `lib/remote_tabix.py`.
- R 4.6.2 (>= 4.3 recommended) with `coloc==5.2.3`, `susieR==0.14.2`, `TwoSampleMR==0.7.14`, `MendelianRandomization==0.10.0` and `psych==2.6.9` installed and accessible to `Rscript`.
- Linux or macOS `bash`. Approximate wall time on a standard 8-core CPU machine: ~15–25 minutes for all 30 steps (primary 4.07-million-test recompute takes ~1 minute; SuSiE-colocalization over 24 regions takes the bulk of the time). Memory peak ~4 GB.
- Set up Python environment before running (install `pysam` together with the other pinned packages):
  ```bash
  python3 -m venv .venv && source .venv/bin/activate
  pip install -r requirements.txt
  # or with conda: conda env create -f environment.yml && conda activate hg-pleiotropy
  ```
  Cross-version note: `stage0c_rebuild_tier_ledger.py` converts its sensitivity flag column to object dtype before assigning `NaN` on non-Tier1_pot rows, so that step runs identically under pandas 2.3.3 and pandas 3.0.1 (verified directly under both versions); `requirements.txt` and `environment.yml` pin the full reference stack (`pandas==2.3.3`) used for the 30/30 cold-start runs.

Run all 30 analysis steps and build `ESM_1.xlsx`:

```bash
unzip ESM_2.zip -d ESM_2_code
cd ESM_2_code
export RSCRIPT="$(which Rscript)"   # set to your Rscript path, e.g. /usr/local/bin/Rscript
bash run_repro.sh /absolute/path/to/runA
```

By default the driver runs with network fallback disabled:
`HG_DISABLE_LIVE_FALLBACK=1`, `HG_LIVE_FETCH=0`, `HG_LIVE_API=0`, `HG_LIVE_LD=0`. It reads only bundled snapshots in `data/`, writes exclusively under the target directory you pass as argument 1, and never modifies the source code directory.

For bitwise numerical determinism independent of host CPU load and core count, both `run_repro.sh` and `run_figures.sh` export `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `BLIS_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1` and `NUMEXPR_NUM_THREADS=1` before invoking Python or R.

Regenerate all six figures from a completed analysis target folder:

```bash
bash run_figures.sh /absolute/path/to/runA
```

Figures are written to `<target>/analysis/figures/out/` (including `official/Fig1.tiff` … `official/Fig6.tiff` at 600 dpi RGB, LZW-compressed, plus EPS and PDF vector files with embedded TrueType fonts).

---

## 2. Exactly what `run_repro.sh` recomputes — and what is archival

The workflow has **30 sequential steps** (`01_stage0_primary_scan` … `30_esm`), run by `run_repro.sh` (`TOTAL_STEPS=30`). Reviewer-facing clarity on scope:

### Recomputed from raw summary statistics / SNP-level snapshots inside the package
1. **Full upstream primary cis-MR screen (4,074,493 tests)**: `stage0_primary_scan.py` reads `data/upstream/finngen_outcome_extracts.npz` (lossless SNP-level outcome extracts from 2,489 FinnGen R12 files, 4,064,537 variant-endpoint records) and `data/upstream/lead_instruments.tsv` (2,044 candidate leads) and **recomputes beta = beta_out / beta_exp, SE = SE_out / |beta_exp|, z and P for every tested protein-endpoint pair**, followed by Benjamini-Hochberg FDR (`q_glob`, `q_prot`, `q_pheno`). It verifies:
   - SAP file MD5 (`065282a3d36cf0168aee829a4726a3c0`) and all 7 locked script MD5 values listed in SAP section 6;
   - global `q_glob < 0.05` hits: 4,880 pairs, exact 100% set overlap with the archived reference (`data/upstream/hits_qglob005_reference.tsv.gz`);
   - non-MHC `q_glob < 0.05` hits: **3,172 pairs across 747 proteins**, written as a newly computed `coloc_hits.tsv.gz` in the run output folder.
2. **Instrument funnel and SAP ledger (`stage0b_upstream_funnel.py`)**: reconciles all **2,833 OIDs** = 789 with no qualifying lead + 308 palindromic + 99 without outcome SNP match + **1,637 tested proteins**, and produces OID exclusion lists, the 1,637-instrument table, the 3,172-hit table and SAP-specified summary tables and downstream BBJ reference (Tables S13–S18 in `ESM_1.xlsx`).
3. **Discordant-protein and bidirectional-colocalization landscape (`stage1_discordance.py`, `stage1c_qtest.py`, `stage1e_pair_table.py`)**: 192 bidirectionally discordant proteins, 65 proteins with H4 >= 0.80 in both directions across 61 cis loci, standard Cochran's Q heterogeneity summaries (overall, per-domain representatives, and pure disease-domain subsets after removing `Other`, `Drug-utilization`, `Anthropometry/lifestyle`). **No correlation-adjusted `z_diff` test is computed or reported**; pairwise effect contrasts are descriptive and carry `cov_assumption` labels.
4. **Deep-panel multi-instrument MR and sensitivity (`stage2a`–`stage2d`, `stage3a`–`stage3f`, `stage6_robustness.py`)**: 12 candidate proteins x 2 directional endpoints = 24 deep-panel edges (purposively selected 10 non-control candidates spanning minimal to maximal strong-colocalization architecture, 1–103 positive and 1–16 negative strong edges per protein, plus biological reference controls FSHB and IL10; across all 12 deep-panel proteins the ranges are 1–103 positive and 1–22 negative strong edges), 4 LD-clumping parameter sets (P < 5e-8 r^2 < 0.05; P < 5e-8 r^2 < 0.01; P < 1e-4 r^2 < 0.05; P < 1e-4 r^2 < 0.01), fixed-effect and multiplicative random-effects IVW, weighted median, MR-Egger slope/intercept/Q (via `TwoSampleMR` in `stage6_egger_coloc.R`), leave-one-out summaries, cis-window coloc prior sensitivity (`p12` = 1e-6, 1e-5, 1e-4), SuSiE-coloc (`susieR`, LD from bundled 1000G EUR dosages), multivariable MR adjusting for BMI, height and current smoking (`stage3c_mvmr.R`, exploratory only, conditional F not computed), EFEMP1 secondary-signal analysis including `rs17278665` (marginal, conditional and combined IVW estimates), and Steiger directionality.
5. **Steiger exposure sample size and prevalence transparency (`stage3e_prepare.py`, `stage3e_steiger.R`)**: `get_r_from_lor` requires general-population disease prevalence, NOT the case-control sample fraction. Primary Steiger therefore never passes the sample case fraction as `prevalence`. Instead, for each of the 24 deep-panel edges we compute `get_r_from_lor` across an assumed general-population prevalence grid {0.001, 0.01, 0.05, 0.10, 0.20, 0.30} (6 levels x 24 edges = 144 rows in Table S12) and report in Table S9 and `steiger_p`/`steiger_dir`: (a) `steiger_p` = worst-case maximum Steiger P across all 6 prevalence levels, and (b) `steiger_dir = TRUE` only when the exposure-greater direction is concordant at ALL 6 levels. `prevalence_at_worst_p`, `steiger_r2_out`, `r2_out_min_grid`, `r2_out_max_grid`, `r_exp`, `r_out_worst_p`, `n_exp_mean` and FinnGen `num_cases`/`num_controls`/`total_n` are all reported in S9. For audit comparison only, the values that sample case fraction would yield are shown in separate explicitly named columns (`steiger_p_sample_fraction`, `r2_out_sample_fraction`, `sample_case_fraction`) and are never used for primary gating. Exposure sample size `n_exp` is the mean `n1` across all cis-region variants in the pair's colocalization input file (per-variant `n1` mean, not mean over instruments). Non-significant Steiger point-estimate concordance is never described as "supported direction".
6. **External outcome-data replication (`stage4b_panukb_replication.py`, `stage4d_r13_replication.py`)**:
   - Pan-UK Biobank (independent external cohort at outcome level, sharing UK Biobank participants with UKB-PPP exposure): **initial 17 ICD-10 proxy mappings** (`stage4b_panukb_replication.tsv`, Table S5a), with nominal replication `rep_sig` (same sign and P < 0.05) and Benjamini-Hochberg `q_bh` across the 17 tests. The post hoc `O63` prolonged-labour proxy for EFEMP1 positive edge is computed separately (`stage4c_efemp1_labour_summary.tsv`, Table S5b) and is **never** fed into primary stratification (Plan A).
   - FinnGen release 13 (`stage4d_r13_replication.tsv`, Table S6): 24 edges; accurately reported as release-robustness replication in the **same FinnGen cohort**, not an independent cohort.
7. **Downstream interpretive stratification (`stage5_build_tables.py`)**: uniform rules classify the 12 candidate proteins into anchor, reference control, secondary and excluded tiers. These downstream labels are explicitly separated from the upstream SAP `Tier 1 / 2 / 3` candidate/adjudication ledgers (Tables S16–S17).
8. **Supplementary workbook (`stage7_build_esm.py`)**: builds `analysis/out/ESM_1.xlsx` with `Cover` (all five metadata fields plus full captions) and 20 data sheets (21 worksheets in total, including `S5a`, `S5b`, `S11b` and `S18`). Row 1 of every data sheet is the column header (`pandas.read_excel(..., header=0)` reads a clean data frame). Captions are also embedded as comments on cell A1, and P-value headers carry underflow notes.

### Archived upstream results used rather than re-estimated from raw region-level data (explicit boundary)
- **Upstream ABF posterior probabilities (H0–H4) for the 3,172 non-MHC hits**: read from the upstream archive `data/upstream/coloc_abf_3172.tsv.gz` and merged onto the recomputed 3,172 hits by recomputed pair ID (`oid__pheno`). The 9 dental/oral endpoints with missing `pair` IDs in the upstream archive (`coloc_class = coloc_na`, H4 = NaN) are retained with `coloc_class = coloc_na` without altering H4. Re-running all 3,172 regional coloc ABF scans from raw region-level summary statistics is **not** part of `run_repro.sh`; the archived upstream scripts (`coloc_prep.py`, `coloc_run.R`) are provided under `data/upstream/coloc_scripts/` for inspection, and **all 24 deep-panel edges are freshly run through coloc ABF, p12 sensitivity and SuSiE-coloc inside `run_repro.sh`**.
- **Upstream novelty search classifications (`novel_screen`, `known`, `uncertain`) and upstream SAP tiers (`tier_pot`, `tier_final`)**: read from `data/novelty_final.tsv.gz` and `data/upstream/tier_table_final.tsv.gz` (generated by the archived scripts under `data/upstream/coloc_scripts/`, including `novelty_final.py`, `build_novelty_log.py` and `stage4_tier.py`). Live PubMed / Open Targets literature re-querying is not repeated in offline reproduction.
- **Open Targets tractability counts (`data/tractability65.tsv`)**: frozen table bundled to keep offline runs bit-for-bit reproducible (`stage5_tractability65.py` reads it and writes `OUT_DIR/stage5_tractability65.tsv`). Set `HG_LIVE_API=1` to re-query the Open Targets GraphQL API live.

### Upstream scripts in `data/upstream/` (do not execute directly)
`data/upstream/locked_scripts/` and `data/upstream/coloc_scripts/` are byte-identical upstream archives (locked_scripts MD5s are asserted against SAP section 6 at every run). They document the exact upstream instrument-building, colocalization, novelty and SAP-tier rules, and contain original local warehouse paths. They are **not** invoked by `run_repro.sh`. `prep/README.md` explains how the bundled lossless outcome snapshot relates to original public FinnGen R12 files.

---

## 3. Online refresh options (optional, not used in default offline reproduction)

| Environment variable | Default | Effect when set to `1` |
|---|---|---|
| `HG_LIVE_LD` | `0` | Bypass `data/ld_snapshot/dos_snapshot.npz` and fetch 1000 Genomes phase 3 EUR VCF regions live from AWS S3 (`https://1000genomes.s3.amazonaws.com`). Newly fetched dosages are cached automatically under `<target>/analysis/ld_dos_parts/` on process exit. |
| `HG_LIVE_FETCH` | `0` | Re-download Pan-UKB and FinnGen R13 summary-statistic regions online instead of using `data/snapshots/panukb_snp_estimates.tsv.gz` and `r13_snp_rows.tsv.gz`. |
| `HG_LIVE_API` | `0` | Re-query Open Targets Platform GraphQL for drug tractability of the 65 proteins. |
| `HG_DISABLE_LIVE_FALLBACK` | `1` | When `1`, R12 outcome lookups are strictly served by bundled snapshots; set to `0` to allow direct FinnGen R12 HTTP fallback if an uncached phenotype is requested. |
| `HG_RESUME` | `0` | If `1`, skip steps that already have a `.done_<step>` marker in `<target>/analysis/logs/`. |

`data/ld_snapshot/` contains `dos_snapshot.npz` (arrays `rsid`, `pos37`, `ref`, `alt`, `dos` on GRCh37 EUR genotypes for every requested instrument/SuSiE/secondary-signal rsID) and `queried_rids.txt` (the union of rsIDs requested by the pipeline, used to guarantee 100% offline cache coverage). LD correlation matrices are computed on the fly by `ld_matrix` in `lib/ld_1000g.py` from these aligned EUR dosage vectors, matching the live-fetch code path.

In the bundled archive, `dos_snapshot.npz` stores 138,464 unique rsIDs (columns `rsid`, `pos37`, `ref`, `alt` encoded as 0=A/1=C/2=G/3=T, and int8 genotype dosages `dos` for 503 1000 Genomes phase 3 EUR individuals) and `queried_rids.txt` lists 31,886 requested rsIDs across all clumping and SuSiE calls. When `keep` is supplied offline, `fetch_region_hg19` returns `{rid: dosage[rid] for rid in keep if rid in store}` without opening any network tabix handle, which is mathematically identical to filtering the online-fetched region dosage dictionary by `keep`.

`data/snapshots/r12_deep_outcomes.tsv.gz` provides FinnGen R12 outcome summary rows for all 420 unique `(pheno, pos)` positions queried by the deep-panel multi-instrument MR (`stage2b_mr.py`, all four instrument sets) and by the EFEMP1 secondary-signal analysis (`stage3d_efemp1_second_signal.py`, including secondary variant rs17278665 at its position). The 780 harmonised instrument-outcome rows in the reference run correspond to 4 instrument-set queries over these same 420 unique positions (1,860 mean/typical repeats due to overlapping clumping sets). Snapshot effect directions are stored aligned to the queried exposure effect allele; `align_outcome_row` in `lib/gwas_lookup.py` handles sign alignment symmetrically. Verification against the reference online-aligned outcomes recovered all 780/780 rows with bitwise max|Delta beta| = 0 and max|Delta SE| = 0, and reproduced `stage3d` fixed-effect IVW estimates to <3e-16.

---

## 4. Supplementary tables in `ESM_1.xlsx` (Online Resource 1)

Generated at `<target>/analysis/out/ESM_1.xlsx`:
- **Cover**: title, journal, author, affiliation (with postal code 230032), e-mail, ORCID, global notes and full captions for all 20 data sheets.
- **S1_Excluded** (Table S1): excluded candidates and per-protein gating reasons.
- **S2_Secondary** (Table S2): secondary candidates under the uniform downstream rules.
- **S3_Tractability65** (Table S3): Open Targets tractability for all 65 bidirectionally colocalized proteins.
- **S4_Discordant** (Table S4): all 192 bidirectionally discordant proteins, descriptive contrasts, case/non-case sample sizes.
- **S5a_PanUKB_17** (Table S5a): Pan-UKB replication for the initial 17 ICD-10 proxy mappings with BH `q_bh`.
- **S5b_EFEMP1_O63** (Table S5b): post hoc exploratory O63 prolonged-labour mapping (excluded from gating).
- **S6_R13** (Table S6): FinnGen R13 release replication for all 24 deep-panel edges.
- **S7_MVMR_IVW** (Table S7): 72 MVMR-IVW models with `beta_uni`, `dir_preserved`, `nom_sig_dir`, `k_cis` and weak-instrument cautions.
- **S8_Robustness** (Table S8): instrument-set robustness, MR-Egger, main-set Cochran Q / random-effects IVW, weighted-median estimates with 10,000-resample bootstrap SE/CI/P and leave-one-out fixed-effect IVW bounds across all four instrument sets.
- **S9_ColocPrior** (Table S9): 24 deep-panel edges with univariable IVW, ABF and p12 sensitivity, SuSiE-coloc under explicit `estimate_residual_variance=FALSE` (main) and `TRUE` (sensitivity, with residual variance estimates and convergence flags), Steiger `r2`, P, direction, `prevalence_grid_min`, `prevalence_grid_max`, `prevalence_at_worst_p`, `r_exp`, `r_out_worst_p`, `n_exp_mean`, `prevalence_source` and sample sizes (`num_cases`, `num_controls`, `total_n`).
- **S10_Coloc65** (Table S10): 65 bidirectionally colocalized proteins with Q statistics, pure disease-domain counts, sample sizes and `cov_assumption` (no `z_diff`/`rho` columns).
- **S11_EFEMP1_second** (Table S11): EFEMP1 secondary signal (`rs17278665`), `r_ld` (exposure-EA coding) and `r_ld_protein_raising_alleles` (+0.2459), marginal, conditional and correlation-aware GLS two-signal estimates.
- **S11b_EFEMP1_HerniaCross** (Table S11b): cross-cohort single-variant and two-signal GLS comparison for R12 K11_HERING, R13 K11_HERING, Pan-UKB K40, R12 HERING_UNILATERAL and R12 O15_LABOUR_LONG.
- **S12_Steiger_PopPrev** (Table S12): 144 Steiger sensitivity rows across population prevalence 0.001–0.30.
- **S13_Hits3172** (Table S13): all 3,172 recomputed non-MHC `q_glob < 0.05` hits with H0–H4 and sample sizes.
- **S14_LeadInstruments1637** (Table S14): all 1,637 tested lead cis instruments with full QC fields.
- **S15_OID_Funnel_2833** (Table S15): all 2,833 OIDs with exclusion reasons and reconciliation.
- **S16_SAP_ColocPos_Novelty** (Table S16): all 1,296 `coloc_pos` pairs with novelty sources and SAP tiers.
- **S17_SAP_Tier_Ledger** (Table S17): SAP v1.0/v1.1 funnel, three FDR calibres, candidate `tier_pot` and partial post hoc adjudication `tier_final` counts (offline-rebuilt with 0/1,296 mismatches by `stage0c_rebuild_tier_ledger.py`).
- **S18_BBJ_Directional** (Table S18): complete non-duplicated BBJ cross-ancestry directional reference long table for all 1,296 `coloc_pos` pairs under SAP mapping `MAP` (unmapped and untested entries explicitly retained).

Note on `0.00E+00`: in P-value and q-value columns formatted as scientific notation, `0.00E+00` denotes floating-point underflow (approximately P < 2.23 x 10^-308); stored numeric values are unchanged.
## Reproducibility additions and provenance clarifications (AMENDMENT_2, SAP v1.2)

1. **Archived SAP documents**: `data/upstream/PREREGISTRATION_SAP_v1.0.md` is byte-identical to v8 (MD5 `065282a3d36cf0168aee829a4726a3c0`, verified against `PREREGISTRATION.md5`). The previously omitted upstream Amendment 1 (`data/upstream/PREREGISTRATION_AMENDMENT_1.md`, MD5 `a4349484289d2a1ec059bad115465b68`) is now bundled verbatim, together with the documentation amendment `data/upstream/AMENDMENT_2.md` prepared under SAP section 5. None of the 7 scripts listed in SAP section 6 (`data/upstream/locked_scripts/`) was modified; their MD5 checksums are verified at runtime by `stage0_primary_scan.py` and `stage0_scan_summary.py`.
2. **Step count and pipeline order**: `run_repro.sh` now executes 30 offline steps with network calls hard-disabled. Four non-gating steps are added relative to v8: `03_stage0c_tier_ledger` (`stage0c_rebuild_tier_ledger.py`), `27_wm_loo` (`wm_loo_robustness.py`), `28_efemp1_gls` (`efemp1_crosscheck.py`) and `29_bbj_directional` (`stage7b_bbj_directional.py`), with the workbook builder at `30_esm`.
3. **New bundled input files** (offline, no network access required):
   - `data/upstream/ledger_inputs/susie_results_28.tsv` (28 upstream Stage B SuSiE rows: 23 pairs inside the 1,296 `coloc_pos` set — 21 with numeric H4 and 2 `no_summary` — plus 5 out-of-set CFHR protein `H7_AMD` adjudication pairs);
   - `data/upstream/ledger_inputs/manual_review_verdicts.tsv` (15 upstream manual novelty review verdicts, columns `oid, symbol, pheno, manual_verdict`);
   - `data/upstream/ledger_inputs/sens500_all_764.tsv` (764 `Tier1_pot` +/-500 kb sensitivity rows);
   - `data/upstream/ledger_inputs/bbj_trait_map.json` and `data/upstream/coloc_scripts/bbj_support.py` (SAP BBJ trait mapping, 31 FinnGen phenotypes to 31 distinct BBJ target phenotypes), plus `data/upstream/coloc_scripts/stage_b_merge.py` (archived upstream merge logic);
   - `data/snapshots/bbj_sap_mapped_slice.tsv.gz` (subset of upstream BBJ `mr_scan.tsv.gz` restricted to OIDs in the 1,296 `coloc_pos` pairs and BBJ targets in `MAP`; 8,477 rows);
   - `data/snapshots/efemp1_wang_crosscheck_snapshot.tsv` (20 rows = 2 variants x 5 dataset-endpoint combinations of raw exposure and outcome betas/SEs aligned to protein-raising alleles).
4. **Workbook structure**: `ESM_1.xlsx` has 21 worksheets (`Cover` plus 20 data sheets: `S1`–`S11` plus `S11b`, `S12`–`S17` plus `S18`). `S17` worksheet name is `S17_SAP_Tier_Ledger`. `stage7_build_esm.py` asserts the exact sheet list, 0 non-black font cells, and absence of internal lock timestamps/hashes in workbook cells and comments.
5. **Interpretive tier semantics**: downstream `anchor` qualification (implemented unchanged in `stage5_build_tables.py`) requires a `novel_screen` edge with an initial Pan-UKB ICD-10 mapping that replicates in Pan-UKB at same-direction `P < 0.05` (and passing Steiger/proxy exclusion gates); `anchor` does not require cross-domain endpoint span. Cross-disease-domain span is a descriptive property of specific anchor pairs (true for TGFB1 and SDCCAG8, not for PDLIM5 whose two endpoints lie in Neoplasm).
