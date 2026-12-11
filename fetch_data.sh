#!/usr/bin/env bash
# Fetches the reference structures and dataset metadata from their public repositories, at the commits the results were made with
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd)
fetch() {
    [ -d "$R/shared/data/$1/.git" ] || git clone -q --filter=blob:none "$2" "$R/shared/data/$1"
    git -C "$R/shared/data/$1" -c advice.detachedHead=false checkout -q "$3"
}
fetch references https://github.com/RNAcentral/rnacentral-probing-references.git cbfd57e
fetch metadata https://github.com/RNAcentral/rnacentral-probing-metadata.git ebb63cc
