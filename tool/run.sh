#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 3 ]; then
  echo "usage: $0 <msa.fasta> <out.nwk> <threads>" >&2
  exit 2
fi

script_dir="$(cd "$(dirname "$0")" && pwd)"
exec "$script_dir/treebuilder" "$1" "$2" "$3"
