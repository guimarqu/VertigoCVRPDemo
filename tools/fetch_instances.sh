#!/usr/bin/env bash
# Download the CVRPLIB sets A, B, E, F, M, P and X, with their best known solutions, into
# instances/<set>/, and check every file against instances/SHA256SUMS.
#
#   tools/fetch_instances.sh            all the sets
#   tools/fetch_instances.sh A P        some sets
#
# CVRPLIB does not state a license, so the files are not committed. Needs curl, sha256sum
# and bsdtar (the archives are .7z files).
set -euo pipefail
cd "$(dirname "$0")/../instances"

URL=https://galgos.inf.puc-rio.br/cvrplib/index.php/en/download
declare -A SET_ID=([A]=4 [B]=5 [E]=9 [F]=10 [M]=11 [P]=12 [X]=17)

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

sets=("$@")
if [ ${#sets[@]} -eq 0 ]; then
    sets=(A B E F M P X)
fi
for set in "${sets[@]}"; do
    id=${SET_ID[$set]:?unknown set $set}
    mkdir -p "$set" "$tmp/$set"
    for kind in instance-set instance-set-bks; do
        curl --fail --silent --show-error --location --retry 3 "$URL/$kind/$id" -o "$tmp/$set.7z"
        bsdtar -xf "$tmp/$set.7z" -C "$tmp/$set"
    done
    find "$tmp/$set" -type f \( -name '*.vrp' -o -name '*.sol' \) -exec cp -t "$set" {} +
    if [ -n "${UPDATE_SHA256SUMS:-}" ]; then
        continue
    fi
    grep " $set/" SHA256SUMS | sha256sum --check --quiet
    echo "instances/$set: $(find "$set" -name '*.vrp' | wc -l) instances," \
        "$(find "$set" -name '*.sol' | wc -l) solutions, checksums ok"
done
