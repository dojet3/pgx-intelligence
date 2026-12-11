# PGx Intelligence - API + frontend + CLI in one image (Python 3.12, Java 21 for PharmCAT)
FROM node:22-slim AS frontend
WORKDIR /fe
COPY frontend/package.json frontend/tsconfig.json ./
COPY frontend/scripts ./scripts
COPY frontend/public ./public
COPY frontend/src ./src
RUN npm install && npm run build

FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends openjdk-21-jre-headless curl \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY pyproject.toml README.md ./
COPY src ./src
COPY config ./config
COPY data/references ./data/references
COPY data/samples ./data/samples
COPY scripts ./scripts
COPY --from=frontend /fe/dist ./frontend/dist
COPY requirements.lock ./
# strip CR in case the build context came from a Windows checkout without .gitattributes
RUN sed -i 's/\r$//' scripts/*.sh \
    && pip install --no-cache-dir -r requirements.lock && pip install --no-cache-dir --no-deps -e . \
    && bash scripts/install_pharmcat.sh
# run as an unprivileged user; only outputs/, uploads and caches are writable
RUN useradd --create-home --uid 10001 pgx \
    && mkdir -p /app/outputs /app/data/uploads /app/data/cache \
    && chown -R pgx:pgx /app/outputs /app/data/uploads /app/data/cache /app/data/samples /app/data/references
USER pgx
ENV PGX_OUTPUTS=/app/outputs
EXPOSE 8000
# 0.0.0.0 is needed inside the container; publish it to localhost only:
#   docker run -p 127.0.0.1:8000:8000 pgx-intelligence
CMD ["pgx", "serve", "--host", "0.0.0.0", "--port", "8000"]
