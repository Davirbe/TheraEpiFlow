# TheraEpiFlow Troubleshooting

Problems you are likely to hit, with the cause and the command that fixes each.
Issues that were fixed in the tool itself are no longer listed. If you hit
something that is not here, see "Reporting a new issue" at the end.

---

## Start here: check the install

Two commands answer most questions before you open a project.

```bash
conda activate TheraEpiFlow

python tests/test_apis.py    # ~1 min, needs network
python tests/selftest.py     # ~2 min, needs network
```

`test_apis.py` checks the five external dependencies one by one and prints a
pass/fail summary: Biopython Entrez, the IEDB MHC-I API, MHCFlurry 2.0,
ToxinPred3's bundled model, and the population-coverage database. Run it first:
it names which dependency is broken, which the pipeline cannot do mid-run.

`selftest.py` then runs all 13 steps end to end on a tiny one-track project
(`projects/bench_selftest`, recreated each run) and prints a per-step table. If
both pass, the install is good.

Both need the IEDB API over HTTPS (`tools-cluster-interface.iedb.org`) and
UniProt (`rest.uniprot.org`). Nothing else leaves the machine.

---

## 1. `conda: command not found` after running `setup.sh`

**Symptom.** `setup.sh` finishes, then `conda activate TheraEpiFlow` returns
`conda: command not found`.

**Cause.** The shell that ran the script never sourced the new conda init, so
`PATH` has no miniconda `bin/`. Most common when your login shell is not bash.

**Fix.** Init your own shell and restart it:

```bash
~/miniconda3/bin/conda init zsh     # or bash, fish, tcsh
exec zsh                            # match the shell you just named
```

---

## 2. `setup.sh` stops and asks you to accept Terms of Service

**Symptom.** During `conda env create`, the install pauses on a question like
`Do you accept the Terms of Service (ToS) for the following channels?` with
`[(a)ccept/(r)eject/(v)iew]`.

**Cause.** `environment.yml` lists the `defaults` channel, whose Terms of
Service conda 24 and newer require you to accept once per machine. It is a
prompt from conda itself, not from this tool.

**Fix.** Type `a` and press Enter. The install then continues on its own.
Nothing here accepts it for you, because accepting is yours to decide: read the
terms with `v` first if your institution has rules about it. `setup.sh` is
otherwise fully non-interactive, so this is the only question it can stop on.

---

## 3. `ImportError: No module named 'pkg_resources'`

**Symptom.** `main.py` exits with this message at startup, or MHCFlurry crashes
on import.

**Cause.** Your environment has `setuptools >= 81`, which removed
`pkg_resources`; MHCFlurry 2.0.6 still imports it. `environment.yml` pins
`setuptools<81`, but `conda env update --prune` does not downgrade a package
that is already installed.

**Fix.** Recreate the environment:

```bash
conda env remove -n TheraEpiFlow
bash setup.sh
```

---

## 4. `predict_binding` fails with no MHCFlurry models

**Symptom.** The step errors while loading the presentation predictor, or
`test_apis.py` reports MHCFlurry as failed with the models missing.

**Cause.** The ~500 MB model download is separate from the conda environment.
`setup.sh` fetches it, but warns and carries on if that download fails, so the
environment can be complete while the models are not.

**Fix.**

```bash
conda run -n TheraEpiFlow mhcflurry-downloads fetch models_class1_presentation
```

---

## 5. `ModuleNotFoundError` for `requests`, `rich` or another dependency

**Symptom.** A step raises `ModuleNotFoundError`, or an IEDB call never
connects.

**Cause.** Almost always the wrong environment is active. Dependencies were
installed into `base`, or `conda activate TheraEpiFlow` was never run in this
terminal.

**Fix.** Confirm which Python you are on, then reinstall if it really is
missing:

```bash
conda activate TheraEpiFlow
which python                      # must be inside envs/TheraEpiFlow
pip install 'requests>=2.31'
```

---

## 6. The IEDB API is unreachable

**Symptom.** `test_apis.py` fails on the IEDB test; `predict_binding` and
`predict_murine` cannot run. Every other step works, because they are local.

**Cause.** A network that blocks the endpoint, or an IEDB outage. The pipeline
reaches it over HTTPS at `tools-cluster-interface.iedb.org`.

**Fix.** Test from a phone hotspot to tell a local block from an outage. If the
hotspot works, ask your network admin to allow that host. There is no offline
fallback: NetMHCpan is the one prediction the tool does not run locally.

---

## 7. WSL2: the environment is not found until WSL restarts

**Symptom.** After the first `setup.sh` inside WSL, `conda activate` works in a
new terminal but not in the one that ran setup. Re-sourcing `~/.bashrc` does not
help.

**Cause.** WSL2 caches the per-session shell environment, so the conda init
lines appended to `~/.bashrc` are not re-read by a running session.

**Fix.** Close every WSL terminal, run `wsl --shutdown` from PowerShell, wait a
few seconds and reopen WSL. This is WSL behaviour, not something the tool can
change.

---

## 8. WSL2: out of memory during prediction

**Symptom.** The run is killed during `predict_binding` or `consensus_filter`.
`free -h` inside WSL shows about half the RAM the host has.

**Cause.** WSL2 allocates roughly half of host RAM to the Linux VM by default.

**Fix.** Create or edit `C:\Users\<you>\.wslconfig` on the Windows side, then
`wsl --shutdown` and reopen:

```ini
[wsl2]
memory=7GB
swap=4GB
```

---

## 9. WSL2: the downloaded archive is not in Windows Explorer

**Symptom.** You used `[z]` in the REPL, chose `~/Downloads/`, and Explorer does
not show the archive.

**Cause.** In WSL, `~` is `/home/<user>` on the Linux filesystem; Explorer reads
`C:\`, which WSL mounts at `/mnt/c/`.

**Fix.** Pick the option the `[z]` menu labels **"Windows Downloads [recommended
on WSL]"**, which writes straight into the Windows folder. If that option is
absent, which happens unless there is a single Windows account under
`/mnt/c/Users/` to guess from, type the destination by hand:

```bash
/mnt/c/Users/<your-windows-username>/Downloads
```

---

## conda is installed somewhere `setup.sh` does not look

`setup.sh` searches `$CONDA_PATH`, `$PATH`, `~/miniconda3`, `~/anaconda3`,
`~/miniforge3`, `/opt/conda`, `/opt/anaconda3`, `/opt/miniconda3` and both
Homebrew Caskroom paths, and prints which one it picked. If yours lives
elsewhere, name it instead of letting setup install a second conda:

```bash
export CONDA_PATH=/path/to/your/conda
bash setup.sh
```

---

## Reporting a new issue

Open a GitHub issue with:

- The exact command you ran and the last ~50 lines of output.
- Whether you are on native Linux, macOS, or WSL.
- The `test_apis.py` summary block.
- Your platform and environment, which separate a machine-specific failure from
  a real bug:

```bash
conda activate TheraEpiFlow
python -c "import platform, os; print(platform.platform()); print(platform.python_version()); print('CPUs:', os.cpu_count())"
free -h | head -2          # Linux / WSL: total RAM
conda list | grep -E "tensorflow|mhcflurry|scikit-learn|pandas|setuptools"
```
