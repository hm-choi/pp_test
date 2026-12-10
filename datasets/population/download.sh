#!/usr/bin/env bash
# Raw files of the Z-test populations, saved to datasets/population/raw/.
#
#     bash datasets/population/download.sh
#
# Extract the Natality and ACS archives (Deflate64, e.g. 7z) to
# raw/natality2025/ and raw/acs2024/ before running prepare.py.
set -eu
cd "$(dirname "$0")"
mkdir -p raw
cd raw

get() { curl -sSL --retry 3 -o "$2" "$1"; ls -l "$2"; }

# ACS 2024 1-year PUMS, person records.
get "https://www2.census.gov/programs-surveys/acs/data/pums/2024/1-Year/csv_pus.zip" acs_2024_csv_pus.zip
# NCHS Natality 2025 public-use file and user guide.
get "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/DVS/natality/Nat2025us.zip" Nat2025us.zip
get "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Dataset_Documentation/DVS/natality/UserGuide2025.pdf" natality_UserGuide2025.pdf
# HMDA 2025 originated conventional loans (FFIEC Data Browser).
get "https://ffiec.cfpb.gov/v2/data-browser-api/view/nationwide/csv?years=2025&actions_taken=1&loan_types=1" hmda_2025_originated_conventional.csv
# HM Land Registry Price Paid Data 2025.
get "http://prod.publicdata.landregistry.gov.uk.s3-website-eu-west-1.amazonaws.com/pp-2025.csv" pp-2025.csv
