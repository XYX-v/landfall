FROM python:3.12-slim

WORKDIR /app
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1

COPY pyproject.toml README.md NOTICE.md LICENSE CITATION.cff ./
COPY src ./src
COPY demo-data ./demo-data
COPY results ./results

RUN pip install --no-cache-dir -e ".[api]"

EXPOSE 8000
ENV LANDFALL_DEMO_DATA=/app/demo-data
CMD ["python", "-m", "landfall", "serve-api", "--host", "0.0.0.0", "--port", "8000"]
