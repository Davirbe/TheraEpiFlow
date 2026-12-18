#!/bin/bash
set -e

ENV_NAME="TheraEpiFlow"
MINICONDA_DEFAULT_PATH="$HOME/miniconda3"

echo ""
echo "=== TheraEpiFlow Setup ==="
echo ""

# ── Step 1: Find or install conda ────────────────────────────────────────────

# Locate conda binary. $CONDA_PATH comes first so a user with a pre-existing
# install can point setup at it explicitly (see TROUBLESHOOTING.md, issue 3)
# instead of having a second conda installed on top of the one they already use.
CONDA_BIN=""
for candidate in \
    "${CONDA_PATH:+$CONDA_PATH/bin/conda}" \
    "$(command -v conda 2>/dev/null)" \
    "$HOME/miniconda3/bin/conda" \
    "$HOME/anaconda3/bin/conda" \
    "$HOME/miniforge3/bin/conda" \
    "/opt/conda/bin/conda" \
    "/opt/anaconda3/bin/conda" \
    "/opt/miniconda3/bin/conda" \
    "/usr/local/Caskroom/miniconda/base/bin/conda" \
    "/opt/homebrew/Caskroom/miniconda/base/bin/conda"; do
    if [ -n "$candidate" ] && [ -x "$candidate" ]; then
        CONDA_BIN="$candidate"
        break
    fi
done

if [ -z "$CONDA_BIN" ]; then
    echo "conda not found. Installing Miniconda..."
    echo ""

    # This installer targets Linux x86_64, matching the platform the README
    # supports (Linux or WSL2). On any other platform, install conda yourself
    # and re-run with: export CONDA_PATH=/path/to/conda-root
    MINICONDA_URL="https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh"

    curl -fsSL "$MINICONDA_URL" -o /tmp/miniconda_installer.sh
    bash /tmp/miniconda_installer.sh -b -p "$MINICONDA_DEFAULT_PATH"
    rm /tmp/miniconda_installer.sh

    CONDA_BIN="$MINICONDA_DEFAULT_PATH/bin/conda"

    # Initialize conda for future shell sessions. `conda init <shell>` writes its
    # block into that shell's own startup file, so passing the wrong shell name
    # leaves `conda activate` undefined (see TROUBLESHOOTING.md, issue 2).
    USER_SHELL_NAME="$(basename "${SHELL:-/bin/bash}")"
    case "$USER_SHELL_NAME" in
        bash|zsh|fish|tcsh|xonsh)
            "$CONDA_BIN" init "$USER_SHELL_NAME"
            echo "conda initialized for: $USER_SHELL_NAME"
            ;;
        *)
            "$CONDA_BIN" init bash
            echo "WARNING: unrecognized shell '$USER_SHELL_NAME'; initialized bash instead."
            echo "         If 'conda activate' is not found, run:"
            echo "             $CONDA_BIN init $USER_SHELL_NAME"
            ;;
    esac
    echo ""
    echo "Miniconda installed at: $MINICONDA_DEFAULT_PATH"
    echo "NOTE: open a NEW terminal before 'conda activate'. The shell that ran"
    echo "      this script has not read the new init block yet."
else
    echo "conda found: $("$CONDA_BIN" --version)  [$CONDA_BIN]"
fi

# Source conda for this session
CONDA_BASE="$("$CONDA_BIN" info --base)"
source "$CONDA_BASE/etc/profile.d/conda.sh"

# ── Step 2: Create or update conda environment ───────────────────────────────

echo ""
if "$CONDA_BIN" env list | grep -q "^${ENV_NAME} "; then
    echo "Environment '${ENV_NAME}' already exists. Updating..."
    "$CONDA_BIN" env update -f environment.yml --prune
else
    echo "Creating environment '${ENV_NAME}'..."
    "$CONDA_BIN" env create -f environment.yml
fi

# ── Step 3: Download MHCFlurry presentation models ───────────────────────────
#
# ~500 MB, stored outside the conda environment. Skipped when already present.
# A failure here must not abort the script: the environment is the expensive
# part and is already built, so we warn and carry on to the final verdict.

echo ""
MODELS_PRESENT=0
if conda run -n "$ENV_NAME" mhcflurry-downloads path models_class1_presentation >/dev/null 2>&1; then
    MODELS_PRESENT=1
fi

MODELS_OK=1
if [ "$MODELS_PRESENT" -eq 1 ]; then
    echo "MHCFlurry presentation models already downloaded, skipping."
else
    echo "Downloading MHCFlurry 2.0 presentation models (~500 MB)..."
    set +e
    conda run -n "$ENV_NAME" mhcflurry-downloads fetch models_class1_presentation
    FETCH_STATUS=$?
    set -e
    if [ "$FETCH_STATUS" -ne 0 ]; then
        MODELS_OK=0
        echo ""
        echo "WARNING: the MHCFlurry model download failed (exit ${FETCH_STATUS})."
        echo "         The environment itself is fine. Re-run just this step with:"
        echo "             conda run -n ${ENV_NAME} mhcflurry-downloads fetch models_class1_presentation"
    fi
fi

# ── Step 4: Verify the install ───────────────────────────────────────────────
#
# Without this, "Setup complete!" is a claim nobody checked. Imports only: no
# network, a few seconds. Use `python -c`, not a heredoc, because `conda run` does not
# forward stdin, so a heredoc would exit 0 having run nothing at all.

echo ""
echo "Verifying installation..."
set +e
conda run -n "$ENV_NAME" python -c "import rich, pandas, numpy, Bio, requests, networkx, matplotlib, openpyxl, jinja2, joblib, sklearn, mhcflurry; from step_registry import STEP_REGISTRY; print('  OK -', len(STEP_REGISTRY), 'pipeline steps registered')"
VERIFY_STATUS=$?
set -e

# ── Step 5: Done ─────────────────────────────────────────────────────────────

echo ""
if [ "$VERIFY_STATUS" -ne 0 ]; then
    echo "=== Setup FAILED verification ==="
    echo ""
    echo "The environment was created but the tool does not import correctly."
    echo "See TROUBLESHOOTING.md, or open an issue with the output above."
    echo ""
    exit 1
fi

if [ "$MODELS_OK" -eq 0 ]; then
    echo "=== Setup complete, with one warning ==="
    echo ""
    echo "Dependencies are fine, but the MHCFlurry models did not download."
    echo "predict_binding will fail until you fetch them (command above)."
else
    echo "=== Setup complete! ==="
fi

echo ""
echo "Activate the environment with:"
echo "    conda activate ${ENV_NAME}"
echo ""
echo "Then check the pipeline end-to-end (needs network, ~80-120s):"
echo "    python tests/selftest.py"
echo ""
