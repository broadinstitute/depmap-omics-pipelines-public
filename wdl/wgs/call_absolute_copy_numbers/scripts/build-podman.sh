#!/usr/bin/env bash
# podman equivalent of build-docker.sh; see that script for argument details.
#
# podman-machine's --ssh agent-socket forwarding is broken on macOS
# (https://github.com/containers/podman/issues/15524), so the key file is mounted
# directly as a build secret instead of forwarding the agent.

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

podman build \
    --platform linux/amd64 \
    -f ../../../../dockerfiles/abs2.Dockerfile \
    --secret id=ssh_key,src="$SSH_KEY_PATH" \
    --build-arg ABSOLUTE2_COMMIT="$COMMIT" \
    --build-arg ABSOLUTE2_REF="$REF" \
    --build-arg BUILD_DATE="$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
    --tag "${IMAGE}:production" \
    --tag "${IMAGE}:${COMMIT:0:12}" \
    .

podman push "${IMAGE}:production"
podman push "${IMAGE}:${COMMIT:0:12}"

gcloud artifacts docker images describe "${IMAGE}:${COMMIT:0:12}" \
    --format="value(image_summary.digest)"
