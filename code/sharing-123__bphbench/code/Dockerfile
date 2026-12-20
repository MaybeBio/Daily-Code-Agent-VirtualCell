FROM node:22-slim AS web
WORKDIR /web
COPY web/package*.json ./
RUN npm ci
COPY web/ ./
RUN npm run build

FROM python:3.12-slim
WORKDIR /app
COPY pyproject.toml README.md PYPI.md LICENSE NOTICE ./
COPY bphbench ./bphbench
COPY server ./server
RUN pip install --no-cache-dir ".[server]"
COPY --from=web /web/dist ./web/dist
RUN useradd -m app && mkdir /data && chown app /data
USER app
ENV DATABASE_URL=sqlite:////data/runs.db WEB_DIST=/app/web/dist
EXPOSE 8000
CMD ["uvicorn", "server.app:create_app", "--factory", "--host", "0.0.0.0", "--port", "8000"]
