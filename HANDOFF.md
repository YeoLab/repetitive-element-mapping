# Handoff — 2026-12-16

## Current state
Branch `refdata-mouse-release` (off `snakemake-integration`). M-10 (`475.15`) done: mouse reference data
(mm10, mm39) re-stamped `20260814`, regeneration script verified byte-for-byte, release tarballs built
locally in `examples/inputs/release/` (not uploaded). Details: `docs/CHANGELOG-refdata-validation-2026-07-25.md` §13.

## What changed this session
- Renamed mouse artifacts `20260811` → `20260814` on disk; updated mm10 YAML + ROADMAP.
- `refdata/regenerate_mouse.sh`: end-to-end regeneration, reproduces all 12 artifacts per assembly.
- `refdata/package_release.sh`: tarball + `MANIFEST.md5` + `SOURCES.md5`.
- `examples/repeat_mapping_SE_mm39.yaml`: template (placeholder sample paths).
- Decompressed `examples/inputs/mm39/downloaded/gencode.vM38.annotation.gtf` (pipeline reads plain GTF).
- CLAUDE.md, prompts/generate_refdata.md: pointers to the above.

## Open issues / next steps
- Upload tarballs to S3 next to the hg38 one — user said local only for now.
- Bug: mm10 example YAML unrunnable; EV245 inputs archived into `eric_ifit_vsv_clips.tar.gz`.
- `-v55`: no mm39 or mouse PE end-to-end run.
- Merge this branch into `snakemake-integration`.

## Gotchas
- Local uncommitted user changes (`profiles/tscc2_snakemake9/config.yaml`, `examples/CCT2_rep1.yaml`,
  `README_DELETED_FILES.md` x2) ride along on the branch — leave them alone.
- `examples/inputs/` is gitignored: renames there are not in git history; the release doc records them.
- RepBase mouse file has a `.fastq` extension but holds FASTA.
