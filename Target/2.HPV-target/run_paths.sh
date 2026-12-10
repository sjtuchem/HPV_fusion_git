# Sourced by the V5 entry points after loading configuration.
PIPELINE_VERSION=5.0.0-early-rescue-dev
if [[ ! -d "${CODE_DIR}" || "$(cd "${CODE_DIR}" && pwd -P)" != "$(cd "${SCRIPT_DIR}" && pwd -P)" ]]; then
    echo "[ERROR] CODE_DIR must resolve to the directory of this release: ${SCRIPT_DIR}" >&2
    exit 2
fi
CODE_DIR="$(cd "${SCRIPT_DIR}" && pwd -P)"
export PIPELINE_VERSION

check_result_root() {
    python3 "${CODE_DIR}/00_guard_result_root.py" "${RESULT_DIR}" "$@"
}
