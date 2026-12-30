#!/usr/bin/env bash
# Write instances of CVRPLIB to benchmark/instances/, in JSON. They are not committed: see
# "Instances and BKS" in the README. Downloads the sets with tools/fetch_instances.sh first.
#
#   benchmark/fetch_instances.sh                    a small selection, from 13 to 101 vertices
#   benchmark/fetch_instances.sh A/A-n44-k6 ...     these ones
set -euo pipefail
cd "$(dirname "$0")/.."

names=("$@")
if [ ${#names[@]} -eq 0 ]; then
    names=(E/E-n13-k4 P/P-n16-k8 P/P-n19-k2 P/P-n22-k8 E/E-n22-k4 E/E-n23-k3 P/P-n23-k8 B/B-n31-k5
        A/A-n32-k5 A/A-n33-k6 E/E-n33-k4 A/A-n39-k5 P/P-n40-k5 F/F-n45-k4 M/M-n101-k10)
fi
for set in $(printf '%s\n' "${names[@]}" | cut -d/ -f1 | sort -u); do
    if [ ! -d "instances/$set" ]; then
        tools/fetch_instances.sh "$set"
    fi
done
mkdir -p benchmark/instances
julia --project=benchmark/reference benchmark/convert_instance.jl benchmark/instances \
    $(printf "instances/%s.vrp " "${names[@]}")
echo "$(ls benchmark/instances | wc -l) instances in benchmark/instances"
