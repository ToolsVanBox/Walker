# syntax=docker/dockerfile:1
# Walker 3.0.0 (corrected Walker 2.x)
# No ENTRYPOINT on purpose: with Docker (e.g. Google Batch) Nextflow appends its task command to an ENTRYPOINT, which
# breaks the task. Call the script explicitly: python /walker/walker.py ...
FROM python:3.12-slim

# procps: 'ps' is needed by Nextflow for task metrics
RUN apt-get update \
 && apt-get install -y --no-install-recommends procps \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /walker
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY walker.py README.md CHANGELOG.md LICENSE ./
RUN chmod +x /walker/walker.py && python /walker/walker.py --version
ENV PATH="/walker:${PATH}" \
    MPLCONFIGDIR=/tmp/walker_mpl
