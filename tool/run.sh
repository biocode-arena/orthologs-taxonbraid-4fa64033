#!/bin/sh
set -eu
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 proteomes.tar out.tsv threads" >&2
    exit 2
fi
tool_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
exec "$tool_dir/taxonbraid" "$@"
