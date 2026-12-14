#!/usr/bin/env bash
# HM Land Registry Price Paid Data 2025 (OGL v3.0).
# freMTPL2freq.csv needs a Kaggle account: download it from
# https://www.kaggle.com/datasets/karansarpal/fremtpl2-french-motor-tpl-insurance-claims
# and extract it to datasets/.
set -euo pipefail
cd "$(dirname "$0")"
curl -fL -o pp-2025.csv \
  http://prod.publicdata.landregistry.gov.uk.s3-website-eu-west-1.amazonaws.com/pp-2025.csv
