#!/usr/bin/env bash
# Regenerate the mouse reference data set (475.15 / M-10) for one assembly.
#   Usage: refdata/regenerate_mouse.sh <mm10|mm39> <outdir>
# Writes the same tree as examples/inputs/<assembly>/ (never writes there).
# Order: parsed_ucsc -> MASTER_FILELIST -> bowtie2 index, UniqueGenomicElements
# (index and BED both read the filelist; the BED reads the .list copy).
# Sources: docs/ROADMAP-refdata.md (M-6 reproduce block, M-5 class-family note),
# generator --help text, bd 475.41/.42/.43/.44/.40/.11, bd memories
# refdata-build-commands, mouse-repbase-drop-exact.
set -euo pipefail

A=${1:?usage: $0 <mm10|mm39> <outdir>}
OUT=${2:?usage: $0 <mm10|mm39> <outdir>}
STAMP=${STAMP:-20260814}
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
IN=${IN:-$REPO/examples/inputs/$A/downloaded}
REPBASE=${REPBASE:-/tscc/projects/ps-yeolab4/genomes/RepBase18.05.fasta/species_specific/mus_musculus_repbase_u1_fixed_v2.fastq}

case $A in
  mm10) GENCODE=gencode.vM23.annotation.gtf; FA=$IN/mm10.fa ;;
  mm39) GENCODE=gencode.vM38.annotation.gtf; FA=$IN/GRCm39.primary_assembly.genome.fa ;;
  *) echo "assembly must be mm10 or mm39" >&2; exit 1 ;;
esac

PY=/tscc/nfs/home/bay001/miniconda3/envs/marine_environment/bin/python   # pybedtools + bedtools
BT2=/tscc/projects/ps-yeolab4/software/miniconda_tscc2/envs/bowtie2-2.5.4/bin
export PATH=$(dirname "$PY"):$BT2:$PATH
export PYTHONPATH=$REPO/bin/python/refdata_generation
G=$REPO/bin/python/refdata_generation
R=$REPO/refdata

PARSED=$OUT/$GENCODE.parsed_ucsc_tableformat
FILELIST=$OUT/MASTER_FILELIST.$STAMP.wrepbaseandtRNA.enst2id.fixed.UpdatedSimpleRepeat.wmiRs.tsv
mkdir -p "$OUT/bowtie2_index"

$PY $G/generate_parsed_ucsc_tableformat.py --gtf "$IN/$GENCODE.gz" --output "$PARSED"

# Both curated RepBase tables, human first (a single table mislabels 182 rows).
$PY $G/generate_master_filelist.py \
  --gtf "$IN/$GENCODE.gz" --parsed-ucsc "$PARSED" \
  --repeatmasker "$IN/$A.repeatmasker.tsv.gz" \
  --rmsk-class-family "$R/$A.rmsk-class-family.tsv.gz" \
  --rmsk-smallrna-bed "$R/$A.rmsk-smallrna.bed.gz" \
  --repbase-species-fasta "$REPBASE" \
  --repbase-drop-exact "$R/repbase18.05-drop-exact.mm.txt" \
  --repbase-class-family "$R/hg38.repbase-class-family.tsv" \
  --repbase-class-family "$R/mm.repbase-class-family.tsv" \
  --family-order "$R/gencode-family-order.txt" \
  --chrom-allowlist "$R/$A.chrom-allowlist.txt" \
  --gtrnadb-fasta "$IN/$A-tRNAs.fa" --gff3 "$IN/mmu.gff3" \
  --rrna-genbank "$IN/rrna/NR_046233.2.gb" \
  --rrna-subunit 18S="$IN/rrna/NR_003278.3.fasta" \
  --rrna-subunit 28S="$IN/rrna/NR_003279.1.fasta" \
  --rfam-family "$R/mm.rfam-family.tsv" \
  --output "$FILELIST"

# No --gff3 here: miRNA records do not belong in the index (475.44).
$PY $G/generate_bowtie2_index.py \
  --parsed-ucsc "$PARSED" --repeatmasker "$IN/$A.repeatmasker.tsv.gz" \
  --repbase-species-fasta "$REPBASE" \
  --repbase-drop-exact "$R/repbase18.05-drop-exact.mm.txt" \
  --master-filelist "$FILELIST" --chrom-allowlist "$R/$A.chrom-allowlist.txt" \
  --fasta "$FA" --gtrnadb-fasta "$IN/$A-tRNAs.fa" \
  --rrna-genbank "$IN/rrna/NR_046233.2.gb" \
  --rrna-subunit 18S="$IN/rrna/NR_003278.3.fasta" \
  --rrna-subunit 28S="$IN/rrna/NR_003279.1.fasta" \
  --output-dir "$OUT/bowtie2_index" \
  --output-prefix MASTER_FILELIST.$STAMP.wrepbaseandtRNA.fa.fixed.fa.UpdatedSimpleRepeat

$PY $G/generate_unique_genomic_elements.py \
  --repeatmasker "$IN/$A.repeatmasker.tsv.gz" --gtrnadb-fasta "$IN/$A-tRNAs.fa" \
  --gff3 "$IN/mmu.gff3" --parsed-ucsc "$PARSED" \
  --master-filelist "${FILELIST%.tsv}.list" \
  --chrom-allowlist "$R/$A.chrom-allowlist.txt" \
  --assembly "$A" --output "$OUT/UniqueGenomicElements.$A.bed"
