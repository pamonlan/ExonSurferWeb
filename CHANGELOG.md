# Changelog

All notable changes to ExonSurferWeb are documented in this file.

## [2.0.0-rc6] - 2026-12-10

### Added
- **Standalone Primer Specificity & Off-Target Check (`/design/offtarget_check/`, Beta)**: synchronous two-stage BLAST specificity check (cDNA transcriptome + whole genomic DNA) for any user-supplied forward/reverse primer pair across all 14 supported species (`OffTargetCheckView`, `offtarget_check.html`, `offtarget_check_results.html`). Opens full-width results in a new tab with the **Potential Non-Specific Amplification View** mismatch cards (`plot_off_target`), primer summary (`Tm`, `%GC`, max 3' dimer, detected/off-target transcripts, genomic amplicons), and individual Forward/Reverse cDNA & genomic BLAST hit tables.
- Added homepage card (*"Already have primers?"*) in `index.html` and navbar shortcuts (`Off-Target Check`, `qPCR Analysis`) in `base.html`.

### Changed
- Pinned `CrisRu95/ExonSurfer` to commit `fec4da5` in `web/Dockerfile.prod` (includes `flank_junction` `d_option = 2` support and `exonsurfer_offtarget.py` / `exon_surfer.py offtarget -f -r`).

## [2.0.0-rc5] - 2026-12-07

### Added
- **3rd junction design mode (`flank_junction`)**: added *"Primers flanking exon junctions only"* (`d_option = 2`) alongside *"Primers spanning exon junctions"* (`d_option = 1`) and *"Primers spanning or flanking exon junctions"* (`d_option = "ALL"`) in `primerblast/models.py`, `base_forms.html`, and `primer_config_forms.html`, automatically dimming/locking overlap fields when flanking-only is selected.
- **Per-transcript exon numbers**: added `get_primer_exon_positions()` in `primerblast/management/transcript_info.py` and integrated clean borderless `Transcript / Forward Exon / Reverse Exon / Total Exons` rows (matching the Forward/Reverse Primer table layout) into both `results_view.html` and `primer_pair_view.html`, plus annotated exon labels in the cDNA legend.
- **Overlap hover tooltips**: added pure-CSS hover tooltips explaining Primer3's `Minimum 3' overlap with junction` and `Minimum 5' overlap with junction` parameters directly on the parameter labels in `base_forms.html`.

### Changed
- **MIQE terminology**: updated home-page reference-gene selector (`index.html`) from *"housekeeping genes"* to *"candidate reference genes (MIQE, Top 50)"* with clarified MIQE stability guidance.

## [2.0.0-rc4] - 2026-11-30

### Added
- **100% designable Top-50 reference genes (700/700)** and precomputed session bundle (`precomputed_hk_sessions.tar.gz`) auto-loaded idempotently on startup, plus `run_all_hk` management command and pinned `ExonSurfer` `6052dbc` (~2x BLAST speedup).
- Auto-healing for Ensembl Plants `.gtf.db` missing name columns (*Zea mays*, *Glycine max*, *Solanum lycopersicum*) and missing *Danio rerio* chr 25, plus `News` v2.0 entry and trailing-slash/404 fixes for precomputed sessions.

## [2.0.0-rc3] - 2026-11-30

### Added
- **Efficiency-corrected qPCR relative quantification (`qpcr_analysis`, Beta)**: independent open-source implementation of the Pfaffl (2001/2002) mathematical model alongside Classical $2^{-\Delta\Delta C_t}$ (Livak & Schmittgen 2001), refactored into focused modules (`utils.py`, `ddct.py`, `pfaffl.py`, `plots.py`). Supports multi-reference geometric averaging (Vandesompele et al. 2002), per-gene PCR efficiency inputs ($E$), pairwise bootstrapping for 68% (SE-equivalent) and 95% confidence intervals, pair-wise fixed reallocation randomization testing for $P(H_1)$, low-sample-size permutation floor warnings, whisker-box plots of simulated ratio distributions ($Y$), automated reference-gene stability warnings, an updated $n=5$ example Excel dataset, and method-specific copy-ready manuscript Methods paragraphs.
- **Beta & Research Use Only disclaimers**: added Beta badges/warnings to the housekeeping toggle (`index.html`, shown only when enabled) and qPCR module (`qpcr_result.html`), Research Use Only footer disclaimer (`base.html`), and Research Use Only / Trademarks / independent-implementation legal notice + updated *BMC Genomics* 2024 citation in `imprint.html`.
- Added qPCR quantification references (Pfaffl 2001, Pfaffl et al. 2002, Vandesompele et al. 2002, Livak & Schmittgen 2001) to `references.html`.

## [2.0.0-rc2] - 2026-11-27

### Added
- Curated Top-50 housekeeping / reference gene dataset (`web/ensembl/data/top50_housekeeping_exonsurfer.csv`, 14 species × 50 genes = 700 genes, 100% verified against ExonSurfer GTF databases, 0 unmapped) built from HRT Atlas, PaGenBase, RED v1, Czechowski 2005, Mughal 2018, Cheng 2017, PMID-backed literature GMTs, and Ensembl/WormBase ParaSite 1-to-1 orthologs.
- `?hk=1` query mode on `/api/<species>/` (`ensembl/views.py`) returning ranked Top-50 housekeeping candidates with evidence tier, sources, and citations.
- `Show recommended housekeeping genes (Top 50)` toggle on the home page (`index.html`) reusing the existing species gene dropdown with instant client-side caching, clickable PubMed/DOI/PMC citations, evidence badges, and an inline MIQE validation note.
- Documented per-species housekeeping gene curation methodology in `FAQ.html` and added full database and primary validation paper citations to `references.html`.

### Changed
- Updated `HousekeepingGene` Django model (`ensembl/models.py`), admin (`ensembl/admin.py`), and re-enabled `populate_housekeeping_genes()` (`ensembl/management/populate_data.py`) reading directly from the versioned CSV.

### Removed
- Removed legacy uncurated `web/Data/HK/` archive and obsolete `prepare_hk_genes.py` / `enrich_hk_with_ensembl_ids.py` scripts.

## [2.0.0-rc1] - 2026-11-26

### Added
- Multi-species configuration registry (`species_config.py`) supporting 14 organisms (Ensembl 108, Ensembl Plants 57, WormBase ParaSite WBPS19) and updated FAQ list.
- `fix_table_txt.py` in Docker entrypoint to regenerate `table.txt` from cached Ensembl cDNA FASTAs for affected species.
- `qpcr_analysis` app (`/qpcr/qpcr_analysis/`): ΔΔCt relative expression calculator with technical-replicate averaging, asymmetric error bounds ($2^{-(\Delta\Delta C_t \pm \mathrm{SD}_{\Delta C_t})}$), Welch's *t*-test on ΔCt, downloadable example Excel file (`/qpcr/example/`), and copy-ready manuscript Methods paragraph.
- `web/.dockerignore` excluding `Data/` and caches from Docker builds.

### Changed
- Upgraded base image to Ubuntu 22.04 and Python 3.10 in `web/Dockerfile.prod`; pinned `CrisRu95/ExonSurfer` commit (`2f7e4d1`) and upgraded `pip`/`setuptools`/`wheel` in builder stage so `pamonlan/pyensembl` builds cleanly.
- Updated `web/requirements.txt` to patch CVEs (`Django>=4.2.30,<5.0`, `certifi>=2026.10.19`, `idna>=3.15`, `requests>=2.33.0`, `sqlparse>=0.6.0`, `urllib3>=2.8.0`, `biopython>=1.87`) and removed runtime linter packages (`pylint` and dependencies).
- Switched home page gene dropdowns (`index.html`) to lazy-load per selected species instead of fetching all 14 species on page load.
- Parked housekeeping-gene population in `populate_data.py` (model/migrations kept intact).

### Fixed
- Fixed `qpcr_analysis` error bars (now asymmetric linear bounds instead of raw ΔCt SD), group-column switching (`get_groups`), `NaN` p-value handling, and CSRF cookie initialization on first visit.
