#!/bin/sh
# Build and run only the adjacent project sources. Pass data and output locations explicitly.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=${PYTHON:-python3}
stage=${1:?Expected a stage}
shift
case "$stage" in
  freeze) "${EXCEL_PYTHON:-$py}" -B "$here/prepare.py" "$@" ;;
  build)
    mkdir -p "$1/build"
    "${CXX:-c++}" -O3 -std=c++17 -fPIC -shared "$here/culture_kernel.cpp" -o "$1/build/culture.dylib" ;;
  validate) "$py" -B "$here/validate.py" "$@" ;;
  structure) "$py" -B "$here/structure.py" "$@" ;;
  fit) "$py" -B "$here/fit.py" "$@" ;;
  audit) "$py" -B "$here/audit.py" "$@" ;;
  weights) "$py" -B "$here/weights.py" "$@" ;;
  calendar) "$py" -B "$here/plot_calendar.py" "$@" ;;
  report) "$py" -B "$here/report.py" "$@" ;;
  bootstrap-support) "$py" -B "$here/support_bootstrap.py" "$@" ;;
  endpoint-support) "$py" -B "$here/support_endpoints.py" "$@" ;;
  support-report) "$py" -B "$here/support_report.py" "$@" ;;
  seal-support) "$py" -B "$here/seal_support.py" "$@" ;;
  seal) "$py" -B "$here/verify_release.py" "$@" ;;
  *) echo "Unknown stage $stage" >&2; exit 2 ;;
esac

