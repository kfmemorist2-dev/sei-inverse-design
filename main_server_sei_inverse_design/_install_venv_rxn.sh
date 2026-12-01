#!/bin/bash
ROOT=<MAIN_SERVER_ROOT>/sei_inverse_design/retro_synthesis_v1
mkdir -p "$ROOT/logs"
LOG="$ROOT/logs/install_venv_rxn.log"
exec >>"$LOG" 2>&1
echo "START $(date '+%F %T %Z')"
if [ -d "$ROOT/.venv-rxn" ]; then
  echo "ABORT: .venv-rxn already exists"
  exit 1
fi
unset PYTHONHOME PYTHONPATH CONDA_PREFIX CONDA_DEFAULT_ENV
export PATH="/usr/local/bin:/usr/bin:/bin"
echo "python: $(/usr/local/bin/python3.11 -V)"
/usr/local/bin/python3.11 -m venv "$ROOT/.venv-rxn"
# shellcheck disable=SC1091
source "$ROOT/.venv-rxn/bin/activate"
echo "venv python: $(command -v python) $(python -V)"
python -m pip install -U pip
python -m pip install "reaction-network[strict]==8.3.0" "mp-api==0.39.4"
python -c "import rxn_network, mp_api, rustworkx; print('ok', getattr(rxn_network, '__version__', 'no-ver'))"
echo "DONE $(date '+%F %T %Z')"
