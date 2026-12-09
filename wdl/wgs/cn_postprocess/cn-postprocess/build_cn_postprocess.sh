#!/usr/bin/env bash
# Build and push the cn-postprocess image, then print the digest to pin in the WDL.

set -euo pipefail

IMAGE="us-central1-docker.pkg.dev/depmap-omics/terra-images/cn-postprocess"
TAG="${1:-production}"

cd "$(dirname "${BASH_SOURCE[0]}")"

docker buildx build \
    --platform linux/amd64 \
    -f Dockerfile \
    -t "${IMAGE}:${TAG}" \
    --push \
    .

gcloud artifacts docker images describe "${IMAGE}:${TAG}" \
    --format="value(image_summary.digest)"
