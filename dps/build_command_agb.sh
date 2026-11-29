#!/usr/bin/env -S bash --login
set -euo pipefail
basedir=$( cd "$(dirname "$0")" ; pwd -P )
conda env update --name boreal --file "${basedir}/above_env_r_3.1.4.yml"

# Fail the build if the R model loader cannot use the MAAP S3 download API.
# Constructing the client does not download data or require model URLs.
conda run --no-capture-output --name boreal Rscript -e '
  stopifnot(requireNamespace("paws", quietly=TRUE),
            requireNamespace("MASS", quietly=TRUE),
            requireNamespace("jsonlite", quietly=TRUE))
  s3 <- paws::s3(region="us-west-2")
  stopifnot(is.function(s3$download_file))
  cat("paws:", as.character(packageVersion("paws")),
      "MASS:", as.character(packageVersion("MASS")), "\n")
'

# Check imports without raster scans or network schema downloads.
conda run --no-capture-output --name boreal python -c 'import rasterio, pystac, rio_stac, antimeridian, jsonschema'
