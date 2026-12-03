#!/usr/bin/env bash
# Start the VegasSNP server (alignment + variant calling + viewer) in the background.
# Behavior:
#  - stops a previous VegasSNP server listening on the port; refuses to touch any other program
#  - runs vegasSNP/server.py bound to 127.0.0.1 and waits until it answers
#  - logs to <LOGDIR>/vegassnp_server.log
# Usage:
#   ./scripts/start_vegassnp_server.sh [PORT] [LOGDIR]
# Environment: PYTHON (default python3), VEGASSNP_THREADS (default: all cores), VEGASSNP_WORKDIR (temp files folder)
# Example:
#   ./scripts/start_vegassnp_server.sh 8001 data/output/logs

set -euo pipefail
PORT=${1:-8001}
LOGDIR=${2:-data/output/logs}
PYTHON=${PYTHON:-python3}
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SERVER="${ROOT}/vegasSNP/server.py"

if [ ! -f "${SERVER}" ]; then
  echo "ERROR: ${SERVER} nu există."
  exit 1
fi

# The aligner/caller programs run on this machine (not in the Docker container)
missing=()
for tool in samtools bcftools; do
  command -v "${tool}" >/dev/null 2>&1 || missing+=("${tool}")
done
if ! command -v bowtie2 >/dev/null 2>&1 && ! command -v bwa >/dev/null 2>&1; then
  missing+=("bowtie2 sau bwa")
fi
if [ ${#missing[@]} -gt 0 ]; then
  echo "ATENȚIE: lipsesc din PATH: ${missing[*]}"
  echo "         Instalează: conda install -c bioconda bowtie2 samtools bcftools"
fi

PID="$(lsof -t -iTCP:"${PORT}" -sTCP:LISTEN 2>/dev/null || true)"
if [ -n "${PID}" ]; then
  if ps -o command= -p ${PID} 2>/dev/null | grep -q "vegasSNP/server.py"; then
    echo "Opresc serverul VegasSNP anterior (PID ${PID})..."
    kill ${PID} || true
    for _ in 1 2 3 4 5 6 7 8 9 10; do
      kill -0 ${PID} 2>/dev/null || break
      sleep 0.3
    done
  else
    echo "ERROR: portul ${PORT} este folosit de alt program (PID ${PID})."
    echo "       Alege alt port: ./scripts/start_vegassnp_server.sh 8002"
    exit 1
  fi
fi

mkdir -p "${LOGDIR}"
LOGFILE="${LOGDIR}/vegassnp_server.log"
ARGS=(--no-browser --port "${PORT}")
[ -n "${VEGASSNP_THREADS:-}" ] && ARGS+=(--threads "${VEGASSNP_THREADS}")
[ -n "${VEGASSNP_WORKDIR:-}" ] && ARGS+=(--workdir "${VEGASSNP_WORKDIR}")

nohup "${PYTHON}" "${SERVER}" "${ARGS[@]}" >"${LOGFILE}" 2>&1 &
NEWPID=$!

for _ in $(seq 1 25); do
  if curl -fs "http://127.0.0.1:${PORT}/api/info" >/dev/null 2>&1; then
    echo "Server VegasSNP pornit (PID ${NEWPID}). Log: ${LOGFILE}"
    echo "Oprire: kill ${NEWPID}"
    exit 0
  fi
  kill -0 ${NEWPID} 2>/dev/null || break
  sleep 0.2
done

echo "ERROR: serverul VegasSNP nu a pornit. Ultimele linii din ${LOGFILE}:"
tail -n 20 "${LOGFILE}" || true
exit 1
