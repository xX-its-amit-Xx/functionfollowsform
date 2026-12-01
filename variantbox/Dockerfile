FROM python:3.11-slim
WORKDIR /workspace
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
COPY pyproject.toml ./
COPY src ./src
RUN pip install --no-cache-dir '.[sandbox,llm]'
USER 10001:10001
ENTRYPOINT ["python", "-m", "variantbox"]
