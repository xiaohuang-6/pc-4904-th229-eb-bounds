#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export LC_ALL=C
cd "$(dirname "$0")"
exec python3 -B verify.py "$@"
