# Builds the prep-abs image used to prep inputs for ABSOLUTE 2.
#
# Build context is this directory.

FROM python:3.13-slim

COPY --from=ghcr.io/astral-sh/uv:0.9 /uv /usr/local/bin/uv

ENV PYTHONUNBUFFERED=1 \
    UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PROJECT_ENVIRONMENT=/app/.venv \
    PATH="/app/.venv/bin:$PATH"

WORKDIR /app

# dependencies first
COPY pyproject.toml uv.lock README.md ./
RUN uv sync --locked --no-install-project --no-dev

COPY prep_abs ./prep_abs
RUN uv sync --locked --no-dev

ENTRYPOINT ["python", "-m", "prep_abs"]
CMD ["--help"]
