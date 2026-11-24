#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
quarto render report.qmd
