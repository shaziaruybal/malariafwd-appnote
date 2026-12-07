#!/bin/sh
# _slim_rusage.sh -- stands in for SLiM in 04_benchmarks.R (MALARIAFWD_SLIM points here), so that each
# run's peak memory is measured: SLiM is a child process of R, invisible to R's memory tools.
#
# A model run -- last argument model.slim, which run_sim() always passes, started in the run's
# directory -- runs the real SLiM under /usr/bin/time and leaves rusage.txt beside the run's
# outputs, where DONE lists it. Anything else (slim -v) goes straight to SLiM. The binary, the
# arguments and the model are the run's own; only the measurement is added.
set -eu
: "${MALARIAFWD_REAL_SLIM:?set MALARIAFWD_REAL_SLIM to the real slim binary}"
last=""
for a in "$@"; do last=$a; done
if [ "$last" = "model.slim" ]; then
  case "$(uname -s)" in
    Darwin) flag=-l ;;   # BSD time: maximum resident set size in bytes
    *)      flag=-v ;;   # GNU time: in kB
  esac
  exec /usr/bin/time "$flag" -o rusage.txt "$MALARIAFWD_REAL_SLIM" "$@"
fi
exec "$MALARIAFWD_REAL_SLIM" "$@"
