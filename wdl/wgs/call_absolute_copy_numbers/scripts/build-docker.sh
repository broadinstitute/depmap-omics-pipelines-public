#!/usr/bin/env bash
# Build and push the abs2 image from a pinned commit of the private getzlab/absolute2
# repo. A git ref is resolved to a commit SHA here, on the host, so the image records
# exactly what was built even though the builder stage (and its .git) is discarded.
#
#   ./build-docker.sh                            # latest on the default branch
#   ./build-docker.sh v1.2.0                     # a tag
#   ./build-docker.sh 1a2b3c...                  # an exact commit
#   ./build-docker.sh main ~/.ssh/id_ed25519     # explicit key
#
# To use your ssh keys you need docker buildx:
#   brew install docker-buildx
#   mkdir -p ~/.docker/cli-plugins
#   ln -sfn "$(which docker-buildx)" ~/.docker/cli-plugins/docker-buildx
#
# If you get 'error getting credentials', change "credsStore" to "credStore" in
# ~/.docker/config.json.

set -euo pipefail

REPO="git@github.com:getzlab/absolute2.git"
IMAGE="us-central1-docker.pkg.dev/depmap-omics/terra-images/absolute2"
REF="${1:-}"
SSH_KEY_PATH="${2:-$HOME/.ssh/id_ed25519}"

cd "$(dirname "${BASH_SOURCE[0]}")"

if [[ -z "$REF" ]]; then
    REF="$(git ls-remote --symref "$REPO" HEAD | awk '/^ref:/ {sub(".*/", "", $2); print $2; exit}')"
fi

if [[ "$REF" =~ ^[0-9a-f]{40}$ ]]; then
    COMMIT="$REF"
else
    COMMIT="$(git ls-remote "$REPO" "$REF" | awk '{print $1; exit}')"
fi

if [[ ! "$COMMIT" =~ ^[0-9a-f]{40}$ ]]; then
    echo "could not resolve '$REF' to a commit in $REPO" >&2
    exit 1
fi

echo "building ${REF} -> ${COMMIT}"

export DOCKER_BUILDKIT=1

docker buildx build \
    --platform linux/amd64 \
    -f ../../../../dockerfiles/abs2.Dockerfile \
    --secret id=ssh_key,src="$SSH_KEY_PATH" \
    --build-arg ABSOLUTE2_COMMIT="$COMMIT" \
    --build-arg ABSOLUTE2_REF="$REF" \
    --build-arg BUILD_DATE="$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
    -t "${IMAGE}:production" \
    -t "${IMAGE}:${COMMIT:0:12}" \
    --push \
    .

gcloud artifacts docker images describe "${IMAGE}:${COMMIT:0:12}" \
    --format="value(image_summary.digest)"
