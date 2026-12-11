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
RUN pip install --no-cache-dir -e ".[api]" && ./scripts/install_pharmcat.sh
ENV PGX_OUTPUTS=/app/outputs
EXPOSE 8000
CMD ["pgx", "serve", "--host", "0.0.0.0", "--port", "8000"]
