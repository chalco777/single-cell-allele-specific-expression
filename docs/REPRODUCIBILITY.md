# Reproducibility scope

This repository contains a complete route for inspecting and rebuilding the final saved-result summaries and figures, plus the processed counts and frozen artifacts needed to rerun gene models.

| Task | Included inputs | Status |
| --- | --- | --- |
| Read the final presentation | Original Keynote and fresh PDF/PPTX exports | Included, unchanged |
| Verify release files | SHA256 inventory | Standard-library helper |
| Recalculate human candidates/overlap/retention/replication | Five gene-level Parquet tables and summaries | Executable helper and original figure checks |
| Regenerate final simulation figures | Null/family audits and saved plotting/PR tables | Original scripts with saved-table flags |
| Rerun primary and secondary count models | Full packed counts, metadata and fold artifacts | Restore inputs, then use public/native runners |
| Regenerate example simulation observations | Deterministic source generators | Executable helper |
| Recreate raw preprocessing | Public-source URLs, checksums and original scripts | Requires separate large downloads |
| Recreate entire historical cluster campaign | Code and statistical protocols | Requires environment, scheduler configuration and regenerated full output tree |
| Recompute exact AP from every original threshold | Exact AP and source hashes included; display curves subsampled | Full source threshold tables not bundled |

The release uses the source files and locally available final results as of 2026-12-03. Full simulation row-level outputs remain outside this compact Git repository; the code, final statistics and audit counts are included. No full multi-day simulation campaign or all-native-baseline refit is implied by preparing this release.

The original cluster scripts include historical absolute paths, user/account names and job registries. They are preserved as execution records; the public helpers provide standalone entry points without submitting or cancelling jobs.

The [release inventory](../data/RELEASE_MANIFEST.json) records byte sizes and SHA256 for every release artifact except itself. Presentation hashes are also recorded in `docs/presentation/manifest.json`. Rebuilding figures can change output-file hashes because PDF metadata and library versions differ, even when numerical values agree. Verify a fresh clone before regeneration.

The English manuscript is a research report of this project. Its positive conclusions are scoped to the tested mechanisms, common count inputs and available human cohort. It is not a claim of completed validation in multiple independent biological studies.
