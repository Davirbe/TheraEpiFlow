# integrate_data

Global step that runs once after every track finished `curate_murine`. Stacks the per-track master tables into a project-wide table and projects a user-configurable VIEW that feeds `generate_report`.

## Why a global step

`curate_murine` already does the heavy per-track JOIN (★ epitopes + conservation + coverage + murine). What was still missing was a project-level union. `integrate_data` is that union, plus the user choice of which columns matter for the construct calculator.

## SRP layout

| File | Role |
|---|---|
| `__init__.py` | Facade that re-exports `IntegrateDataStep` for `STEP_REGISTRY`. |
| `step.py` | `IntegrateDataStep(BaseGlobalStep)`: orchestrates load → prompt → project → write → audit. Owns the pre-step page ClassVars. |
| `core.py` | Pure pandas: track loading, project-wide stacking, anchor-mutation aggregation, VIEW projection. No Rich, no openpyxl, no `input()`. |
| `io.py` | XLSX writers (FULL + VIEW + CSV sidecar). Owns the canonical palette mirrored from other modules. |
| `prompts.py` | Rich-based numbered-list checkbox UI for VIEW column customization. |

## Outputs (in `data/output/`)

| File | What |
|---|---|
| `MASTER_TABLE_FULL_{project}.xlsx` | Every column from every track, with `track_id` + `organism` + `protein` prepended. Audit-grade dump, no cell coloring. |
| `MASTER_TABLE_VIEW_{project}.xlsx` | User-selected columns, English display headers, canonical palette. No `track_id`; identity is `organism` + `protein`. |
| `MASTER_TABLE_VIEW_{project}.csv` | Same VIEW with display headers, in CSV. |
| `MASTER_TABLE_AUDIT_{project}.json` | Track counts, skipped tracks, populations, chosen columns, generation timestamp. |

## VIEW colour scheme

The FULL XLSX is an uncoloured audit dump. The VIEW XLSX reuses the same palette as the per-step writers, so a column means the same thing here as in its source step:

| Colour | Hex | Applies to |
|---|---|---|
| Light grey | `D9D9D9` | Header row |
| Light orange | `FFE4B5` | Percentile columns |
| Pink | `FFB6C1` | HLA-count columns |
| Green scale | `00B050` / `92D050` / `FFFF99` / `FF9999` | Conservation label cells (perfect / high / moderate / low) and murine label cells (optimal / good / borderline / non_binder) |
| Coverage band | `92D050` / `FFFF99` / `FF9999` | Per-population coverage cells (high / moderate / low) |

## Customization flow

On the first run for a project, the user is asked:

```
Use default VIEW columns? [Y/n]
```

- `Y` → default selection (Organism, Protein, Peptide, Best percentile, HLA alleles bound, Coverage (per population), HLA alleles list, Conservation 100% / @ threshold, Conservation label, Murine binding + tooltip cols).
- `n` → opens a numbered checkbox UI with the full catalog grouped by topic (binding / safety / conservation / coverage / murine). Toggle by typing numbers; Enter confirms.

The choice is persisted to `project_config.json` under:

```json
"step_overrides": {
  "integrate_data": {
    "view_columns": "default"            // or a list of column names
  }
}
```

Reruns reuse the persisted choice silently. To re-open the prompt, redo the step with `[r] redo` in the REPL, which re-asks the configuration before running.

A selected column that the data does not carry is dropped silently (`project_view` keeps only names present in the FULL table), so a VIEW saved by an older project still projects cleanly.

## Optional columns

Off by default; opt in via the checkbox UI:

- `netmhcpan_el_percentile`, `mhcflurry_presentation_percentile`: per-method percentiles for the best allele
- `calis_score`: Calis 2013 immunogenicity index; higher is better, `> 0` means "more likely immunogenic than not"
- `calis_immunogenic`: boolean flag for `calis_score > 0` — the cut `consensus_filter` used to make, now a column
- `pct_identity_90`, `pct_identity_80`: additional conservation thresholds
- `n_mutations_safe`, `n_mutations_risky`: anchor-mutation aggregation read on demand from `CONSERVATION_MUTATIONS_{track_id}.xlsx`
- `toxinpred3_score`: ToxinPred3 probability; **higher is worse**, `≥ 0.38` is labelled `Toxin`

`toxinpred3_label` is the one annotation that is **on** by default, under the `Safety` group. Since `screen_toxicity` stopped removing peptides, that label is the only thing on screen saying a `Toxin`-labelled peptide is sitting in the table.

## Reuse map

- `BaseGlobalStep` contract → `modules/base_step.py`
- Track → organism/protein lookup → `utils.naming.parse_track_id`
- XLSX palette → mirrors `modules/select_representatives/__init__.py`, `modules/analyze_conservation/io.py`, `modules/population_coverage/io.py`
- Persistence helper → `utils.project_manager.save_project_config`
- End-of-step summary → `utils.step_summary.print_step_summary`

## Verification

```bash
python main.py --project hpv16     --step integrate_data    # 5-track real case
python main.py --project scer_test --step integrate_data    # 2-track small case
pyflakes modules/integrate_data utils/naming.py
```
