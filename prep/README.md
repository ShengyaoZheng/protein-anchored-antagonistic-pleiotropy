# Upstream stage location

In this release package, the primary cis-MR screen is executed inside `run_repro.sh` by `stage0_primary_scan.py`, not by external `prep/` scripts:

- Inputs inside `data/upstream/`:
  - `PREREGISTRATION_SAP_v1.0.md` and `PREREGISTRATION.md5` (locked SAP, MD5 verified at runtime);
  - `locked_scripts/` (seven upstream scripts whose MD5 values are listed in SAP §6 and verified at runtime);
  - `coloc_scripts/` (upstream colocalization, novelty and tier scripts archived for inspection; they contain original warehouse paths and are NOT invoked by `run_repro.sh`);
  - `lead_instruments.tsv` (2,044 independent cis lead variants across 2,044 OIDs) and `instruments_summary.tsv` (all 2,833 windowed OIDs with lead counts);
  - `finngen_outcome_extracts.npz` (lossless compressed SNP-level outcome extracts for the 1,736 non-palindromic lead positions across all 2,489 FinnGen R12 endpoints, 4,064,537 source rows, sufficient to recompute all 4,074,493 tested protein-endpoint pairs);
  - `hits_qglob005_reference.tsv.gz` and `coloc_abf_3172.tsv.gz` and `tier_table_final.tsv.gz` (upstream reference outputs used only for automated equivalence assertions, not as downstream inputs).

Running `bash run_repro.sh` from an empty output directory recomputes the 4,074,493 primary tests, global/protein/phenotype BH q values, the 3,172 non-MHC hits and `coloc_hits.tsv.gz` directly using `stage0_primary_scan.py` (which is step 1 of `run_repro.sh`). The bundled lossless `finngen_outcome_extracts.npz` already contains every SNP-outcome row required for all 4,074,493 tested protein-endpoint pairs, so full recomputation requires no network access and no external FinnGen files. `lib/gwas_lookup.py` can also read a local FinnGen R12 release directory when `HG_FINNGEN_R12_RELEASE` is set (used only for live-style lookups, not needed by the default offline run). To build `finngen_outcome_extracts.npz` from scratch on a local full FinnGen R12 release, the equivalent extraction is a direct per-position lookup of each of the 1,736 non-palindromic lead positions in the corresponding `<PHECODE>.finngen_r12.tsv.gz` file; upstream scan/colocalization scripts are archived byte-identically in `data/upstream/locked_scripts/` and `data/upstream/coloc_scripts/`.
