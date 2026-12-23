# Deleted files

Large regenerable or re-downloadable files under this folder were deleted to save space (storage audit 2026-11-01, `codebase/audit.md`).
Paths are relative to this folder. Regeneration was tested in `/tscc/lustre/ddn/scratch/bay001/reproduce-codebase-data` (reports/ there).

## repetitive-element-mapping conda envs

- Tier: TIER 1 — regeneration verified
- Size: 3 paths, 1.5G

### How to regenerate

Conda envs and snakemake state. Rebuilt automatically by any run with `--profile profiles/tscc2_snakemake9` (sets `--use-conda --conda-prefix conda-env`). Verified: pinned versions match (unpinned htslib drifts 1.23.1 → 1.24).

### Deleted (3)

```
conda-env
examples/conda-env
.snakemake
```
