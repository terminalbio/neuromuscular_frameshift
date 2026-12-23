# nm-frameshift-project

> **Status: Active Research Project**
> **Principal Researcher:** Hamza Abdullah ([terminalbio](https://terminalbio.com))
> **Affiliation:** Master of Biomedical Science (Genetic Counseling), Universitas YARSI, Jakarta, Indonesia

---

## Overview

Computational genomics pipeline benchmarking **alternative splicing rescue** of frameshift variants across **882 nuclear neuromuscular disease genes** (GRCh38 / MANE Select / GENCODE Primary), integrating:

- **Variant registries:** gnomAD & ClinVar (`89,588` coding variant×gene entries; `83,018` MANE-Select frameshifts)
- **Transcript & NMD modeling:** Exon-structure / reading-frame checks and 50–55 nt EJC rule benchmarking
- **Splicing rescue discovery:** Route 1 (exon skipping) and Route 2 (alternative donor / alternative acceptor)
- **Tissue validation:** GTEx skeletal muscle junction support (with left ventricle & atrial appendage comparisons)
- **Protein domain integrity:** InterPro domain-retention screening (Stage 7)
- **Deep-learning splicing validation:** SpliceAI delta-score predictions (Stage 8, scored on Colab)
- **Statistical synthesis:** Gene-stratified Cochran–Mantel–Haenszel (CMH) tests conditioned on `MFS=Y`

---

## Pipeline Structure (Phases 1–9)

| Phase | Script | Role |
| :--- | :--- | :--- |
| Phase 1 | `phase1_gene_inventory.py` | Disease gene inventory (`1,327` genes; Group A `919`, Group B `379`, Group C `29`) |
| Phase 2 | `phase2_transcript_db.py` | Nuclear-only transcript reference database (`882` genes; 37 `MT-*` excluded) |
| Phase 3 | `phase3_variant_collection.py` | Left-anchored gnomAD & ClinVar variant registry (`89,531` unique keys) |
| Phase 4 | `phase4_transcript_consequences.py` | Transcript-specific CDS consequence mapping (`1,851,643` variant×transcript rows) |
| Phase 4b | `phase4b_stats_nmd.py` | Clean frameshift filtering & NMD prediction (`83,018` MANE-fs) |
| Phase 6 | `phase6_splice_rescue.py`, `phase6_enrich_audit.py` | Splice-rescue candidate screening & gene-stratified enrichment |
| Phase 6b | `phase6b_gtex_junctions.py`, `phase6b_gtex_validation.py` | GTEx skeletal muscle junction quantification & PSI validation |
| Phase 7 | `phase7_protein_domains.py` | InterPro domain retention & Level-3 candidate tiering (`35` scored, `13` L3) |
| Phase 8 | `phase8_spliceai.py` | SpliceAI scoring (`35/38` scored; `14 >= 0.2`; `3 SPEG` unscored) |
| Phase 9 | `phase9_stats.py`, `synthesize_pipeline.py`, `mfs_cmh_audit.py` | Cross-phase reconciliation, synthesis table & `MFS=Y`-conditioned CMH audit |

*(Diagnostic utilities such as `phase4_diagnose.py`, `phase4_explain_variant.py`, and `phase4_refit_check.py` are also included if present.)*

---

## Key Verified Findings (Snapshot v1.0)

- **Primary enrichment (`MFS=Y` gene-stratified CMH, gnomAD-only PASS vs. ClinVar-only P/LP):**
  - Route 1 exon skipping (`skip_gp_wt_ok`): `gn=2,679/30,228 (8.86%)` vs. `cv=1,717/28,899 (5.94%)`, **CMH OR = 1.58 [1.45–1.72]**, `p = 1.26e-27`
  - Route 1 MANE-only (`skip_mane_wt_ok`): `gn=56/30,228 (0.19%)` vs. `cv=10/28,899 (0.03%)`, **CMH OR = 5.24 [2.50–10.99]**, `p = 1.01e-06`
  - Route 2 `l2_compact_primary`: collapses from unstratified `CMH OR = 32.21 [13.97–74.27]` to **`MFS=Y` CMH OR = 7.59 [1.04–55.35], `p = 0.107`** (controlling for `MFS=N` isoform ascertainment)
- **Level-3 candidates (`n = 13`, verified route match across Phases 6/6b/7/8):** `ADAR` (4, incl. sole ClinVar P/LP hit `1:154590245:CCT:C`), `PPFIBP1` (3), `SPEG` (3, unscored in SpliceAI), `INPP4A` (2), `OTOF` (1)
- **Known exclusions & scope notes:**
  - `37` mitochondrial (`MT-*`) genes excluded at Phase 2 (nuclear-only scope).
  - `SELENON` (`102`), `ORAI1` (`68`), and `VMA21` (`6`) lack clean MANE Select frameshift rows (`p4b_mane_class = ''`).
  - `379/83,018` (`0.46%`) `MFS=Y` variants absent from Phase 6 (predominantly edge insertions); `GUSB` (`7:65979490:G:GTAAAC`) dropped pre-write in Stage 7 (`not_entirely_in_ref_cds`), scored `1.00` `acceptor_gain` in Phase 8.

---

## Requirements & Running

- Python 3.10+ (standard library only for Phases 1–7, Phase 9, and synthesis/audit scripts)
- SpliceAI (run on Google Colab GPU for Phase 8; outputs placed in `phase8_output/`)

---

## Status & Next Steps

This repository represents an **active research project** under ongoing manual curation (`ADAR`, `PPFIBP1`, `SPEG`, `INPP4A`, `OTOF`) and manuscript preparation. Large raw datasets (ClinVar, gnomAD, GTEx matrices, and full per-variant CSVs) are excluded from version control and archive packaging.

## License

Code released under the MIT License (unless otherwise noted for third-party reference datasets).
