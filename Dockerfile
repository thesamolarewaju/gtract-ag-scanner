# REPAG splice-acceptor scanner — Hugging Face Spaces (Docker SDK)
FROM python:3.11-slim

# ViennaRNA wheels are self-contained on manylinux; no apt build deps needed.
WORKDIR /app

# install deps first (layer caching)
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# app code
COPY . .

# HF Spaces expects the app on port 7860
ENV PORT=7860
EXPOSE 7860

# uvicorn honours $PORT; --host 0.0.0.0 so it's reachable from outside the container
CMD ["sh", "-c", "uvicorn app:app --host 0.0.0.0 --port ${PORT:-7860}"]
