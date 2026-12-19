#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CXX=""
if [[ -x /opt/nbb-agent-env/bin/g++ ]]; then
  CXX=/opt/nbb-agent-env/bin/g++
elif command -v g++ >/dev/null 2>&1; then
  CXX="$(command -v g++)"
else
  echo "Error: g++ not found" >&2
  exit 1
fi

mkdir -p "$SCRIPT_DIR/bin" "$SCRIPT_DIR/build_obj"
trap 'rm -rf "$SCRIPT_DIR/build_obj"' EXIT
CXXFLAGS=(-std=c++20 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -pthread)
SRCS=(main bgzf fasta bam active_region assembler pairhmm genotyper caller)
for ((i = 0; i < ${#SRCS[@]}; i += 4)); do
  PIDS=()
  for ((j = i; j < i + 4 && j < ${#SRCS[@]}; ++j)); do
    s="${SRCS[$j]}"
    "$CXX" "${CXXFLAGS[@]}" -c "$SCRIPT_DIR/src/${s}.cpp" -o "$SCRIPT_DIR/build_obj/${s}.o" &
    PIDS+=($!)
  done
  for pid in "${PIDS[@]}"; do
    wait "$pid"
  done
done
OBJS=()
for s in "${SRCS[@]}"; do
  OBJS+=("$SCRIPT_DIR/build_obj/${s}.o")
done
"$CXX" "${CXXFLAGS[@]}" "${OBJS[@]}" -o "$SCRIPT_DIR/bin/haploloom"
