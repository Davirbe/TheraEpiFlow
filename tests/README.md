# tests/

Four files. Two you run to check an install, two the first one is built from.
None of them is a pytest suite — they are plain scripts, run directly.

| File | What it is |
|---|---|
| `test_apis.py` | Checks the five external dependencies one at a time |
| `selftest.py` | Runs all 13 pipeline steps end to end on a tiny project |
| `seed_project.py` | Creates a configured project without the interactive wizard |
| `run_replicate.py` | Runs every step of an existing project, recording timings |

## test_apis.py

```bash
conda activate TheraEpiFlow
python tests/test_apis.py          # ~1 min, needs network
```

Five independent checks, each printing its own pass/fail plus a summary at the
end. **Run this first when something is wrong**: it names the broken dependency,
which a failing pipeline run cannot do, because a step only reports that it
failed.

| # | Checks | How |
|---|---|---|
| 1 | Biopython Entrez | Fetches one GenBank record |
| 2 | IEDB MHC-I API | One real prediction request to the endpoint, imported from `predict_binding.core` so this test cannot drift from the code |
| 3 | MHCFlurry 2.0 | Imports `Class1PresentationPredictor` and loads the presentation models |
| 4 | ToxinPred3 | Resolves the bundled `.pkl` through the step's own `_get_model_path()`, deserializes it and scores one peptide |
| 5 | Population coverage | Loads the allele-frequency pickle and confirms the `World` population is present |

Tests 1, 2 and 3 need network (IEDB and NCBI); 4 and 5 are local.

## selftest.py

```bash
python tests/selftest.py           # ~2-3 min, needs network
```

Seeds a one-track HPV16 E7 project called `bench_selftest` and runs every step
in registry order, printing a table of step, track, status and elapsed time.
Exits non-zero if any step fails.

Two things worth knowing before you run it:

- It **deletes and recreates** `projects/bench_selftest` each run (`overwrite=True`).
  Never use that project name for real work.
- The project is **left on disk** afterwards, so you can inspect the intermediate
  files and open the generated HTML report in a browser. That is the quickest way
  to see what a finished run produces.

It redirects stdin to `/dev/null` so every interactive prompt falls back to its
default instead of blocking — which is also why a successful self-test does not
prove the prompts work, only that the pipeline does.

## seed_project.py

Creates a project the way the wizard would, without asking anything: tracks, HLA
panel, every step threshold, the folder layout and the initial `pipeline.json`.
Use it to script a run, or to set up a project for `run_replicate.py`.

```bash
python -m tests.seed_project --preset hpv16_e7_tr1 --label my_run
```

| Object | Purpose |
|---|---|
| `TrackSpec` | Dataclass describing one organism + protein pair |
| `PRESETS` | Ready-made track sets: `hpv16_e7_tr1`, `hpv16_e7_tr3`, `sars_nucleo_tr1`, `sars_nucleo_tr3`, `clinic` |
| `seed_project(...)` | Creates the project and returns its name |
| `destroy_project(name, missing_ok=True)` | Deletes a seeded project |

`hpv16_e7_tr1` is the preset the self-test uses: one track, a 98 aa protein, the
fastest realistic target.

## run_replicate.py

Runs every step of a project that already exists and writes a JSON report of how
long each step took.

```bash
python -m tests.run_replicate --project bench_selftest
python -m tests.run_replicate --project bench_selftest --seed-only
```

| Flag | Effect |
|---|---|
| `--project` | Required. The folder name under `projects/` |
| `--out` | Where to write the timing JSON. Default `tests/results/_adhoc/{project}_timings.json` |
| `--seed-only` | Validates that the project exists and every step class imports, without running a step |

`--seed-only` is the cheap check to run after changing `step_registry.py`: it
proves every step still imports before you spend minutes discovering otherwise.

## What is not here

Instrumentation that characterizes the pipeline for the thesis — replicate
experiments, metric collection and chart generation — is deliberately not part of
this repository. It measures the pipeline rather than testing it, and running it
takes hours.
