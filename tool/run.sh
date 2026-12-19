#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "Usage: $0 <reads.bam> <ref.fa> <out.vcf> <threads>" >&2
  exit 2
fi

READS_BAM="$1"
REF_FA="$2"
OUT_VCF="$3"
THREADS="$4"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$SCRIPT_DIR/bin/haploloom"

if [[ ! -x "$BIN" ]]; then
  echo "Error: binary not built at $BIN; run build.sh first" >&2
  exit 1
fi

exec "$BIN" "$READS_BAM" "$REF_FA" "$OUT_VCF" "$THREADS"
