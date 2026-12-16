# syntax=docker/dockerfile:1
#
# Builds the abs2 (ABSOLUTE 2) image from a pinned commit of the private
# getzlab/absolute2 repo. Use build-docker.sh or build-podman.sh, which resolve a git
# ref to a commit SHA and mount your SSH key as a build secret.

FROM rust:1.92 AS builder

# full 40-character commit SHA, resolved by the build scripts
ARG ABSOLUTE2_COMMIT

RUN apt-get update && apt-get install -y --no-install-recommends \
    git \
    openssh-client \
    && rm -rf /var/lib/apt/lists/*

RUN mkdir -p -m 0700 ~/.ssh && ssh-keyscan github.com >> ~/.ssh/known_hosts

WORKDIR /src

# full clone, not --depth 1: build.rs uses vergen-gitcl, whose `git describe` needs tags
RUN --mount=type=secret,id=ssh_key,mode=0400 \
    sh -c 'eval $(ssh-agent) >/dev/null \
        && ssh-add /run/secrets/ssh_key \
        && git clone --quiet git@github.com:getzlab/absolute2.git . \
        && git checkout --quiet "$ABSOLUTE2_COMMIT"' \
    && { echo "commit=$(git rev-parse HEAD)"; \
         echo "describe=$(git describe --tags --always --dirty --long)"; \
         echo "built=$(date -u +%Y-%m-%dT%H:%M:%SZ)"; } > /absolute2-build.txt \
    && cargo install --path=. --locked

FROM ubuntu:24.04

ARG ABSOLUTE2_COMMIT
ARG ABSOLUTE2_REF
ARG BUILD_DATE

# the builder stage is discarded, so these are the only record of what was built
LABEL org.opencontainers.image.source="https://github.com/getzlab/absolute2" \
      org.opencontainers.image.revision="${ABSOLUTE2_COMMIT}" \
      org.opencontainers.image.version="${ABSOLUTE2_REF}" \
      org.opencontainers.image.created="${BUILD_DATE}"

# wget and gzip are needed by `abs2 download-ref-files`; python3 by the
# plotting paths in plots-rs. ca-certificates for HTTPS downloads.
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    gzip \
    python3 \
    wget \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /usr/local/cargo/bin/abs2 /usr/bin/abs2
COPY --from=builder /absolute2-build.txt /etc/absolute2-build.txt

WORKDIR /data

CMD ["abs2", "--help"]
