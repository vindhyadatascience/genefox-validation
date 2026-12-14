# syntax=docker/dockerfile:1.7
# Standalone pinned R validation container for GeneFox-vs-R reproducibility.
# Matches the `r-tests` stage defined by `r-validation-env.json`.
FROM rocker/r-ver:4.6.2@sha256:8739c76d2d9316698a7145b032601f1e82249fdee34670d7b4a0a40d6bacd95a
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates libatomic1 libcurl4-openssl-dev libxml2-dev libssl-dev \
    libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
    libpng-dev libtiff-dev libjpeg-dev libsqlite3-0 libzstd1 \
    && rm -rf /var/lib/apt/lists/*
COPY r-validation-env.json /opt/genefox/container/r-validation-env.json
COPY install-r-tests.R /opt/genefox/container/install-r-tests.R
RUN Rscript /opt/genefox/container/install-r-tests.R
WORKDIR /work
