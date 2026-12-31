# Reproducibility Instructions

Environment: Python 3.15.2; NumPy, SciPy, pandas, h5py, matplotlib; Tectonic 0.17.0 for LaTeX. No GPU.

## Run checks

```bash
python FREEBUFF_DARK_SIREN_PHASE3/phase3_audit.py
python FREEBUFF_DARK_SIREN_COMPLETION/11_REPRODUCIBILITY_PACKAGE/run_tests.py
python FREEBUFF_DARK_SIREN_PHASE2/06_REPRODUCIBILITY/verify_phase2.py
```

Expected: 32/32 Phase 3 checks, 9/9 Phase 1 tests, 17/17 Phase 2 checks.

## Regenerate Phase 3 informative simulation

```bash
python FREEBUFF_DARK_SIREN_PHASE3/cluster_informative_study.py
```

Writes `cluster_informative_phase3_results.csv`, `_meta.json` and `_stdout.txt`. Seed 20270301; R=500, B=100.

## Regenerate SDSS program breakdown

```bash
python FREEBUFF_DARK_SIREN_PHASE3/provenance/query_sdss_programs.py
```

Queries SkyServer DR18 `SpecObjAll JOIN PhotoPrimary`; writes `sdss_spec_program_breakdown.json`.

## Rebuild manuscripts

```bash
cd FREEBUFF_DARK_SIREN_PHASE3/manuscript
python generate_variants.py
tectonic -X compile main_manuscript.tex --outdir build --keep-logs
tectonic -X compile main_manuscript_blinded.tex --outdir build --keep-logs
tectonic -X compile supplement.tex --outdir build --keep-logs
tectonic -X compile main_manuscript_mnras.tex --outdir build_mnras --keep-logs
```

The final build has no overfull boxes and no undefined references in any of the four PDFs.

## Archive verification

`FREEBUFF_ARCHIVE/HASH_MANIFESTS/verify_archive_hashes.py` checks every archived file against `ARCHIVE_SHA256_MANIFEST.txt`.
