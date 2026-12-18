# consensus_filter

Takes the two prediction tables from `predict_binding` (NetMHCpan EL and MHCFlurry presentation, both at the peptide × allele level), produces a single consensus table at the peptide level, and annotates it with Calis 2013 immunogenicity scores.

The step has one filtering stage and one scoring stage:

1. **Presentation filter**: keep only peptides predicted as binders by *both* tools (`%Rank ≤ 2.0` for each), consolidate to one row per peptide carrying the joined HLA list. This is the only cut the whole pipeline still makes.
2. **Immunogenicity scoring**: score every surviving peptide with the vendored Calis 2013 implementation and record the result. Nothing is dropped: `calis_score > 0` sets the `calis_immunogenic` flag, and a negative score is a column to sort on rather than a verdict. Calis is one predictor among several, and its own paper reports it as a weak discriminator for a single peptide.

## Code layout

Split by responsibility (one role per file):

| File | Responsibility |
|---|---|
| `step.py` | `ConsensusFilterStep` orchestration: `run` and `describe_outputs` |
| `core.py` | Column resolution, Stage-1 presentation filter, Stage-2 Calis scoring |
| `prompts.py` | Interactive threshold selection |
| `render.py` | Rich progressive per-stage tables |
| `predict_immunogenicity.py` | Vendored Calis 2013 implementation (**DO NOT MODIFY**) |
| `__init__.py` | Facade that re-exports `ConsensusFilterStep` |

## Inputs

Under `data/intermediate/{track_id}/predictions/`:

- `PRED_NET_{track_id}.csv`: NetMHCpan EL multi-row schema (one row per peptide × allele).
- `PRED_FLURRY_{track_id}.csv`: MHCFlurry presentation multi-row schema.

## Configuration

Asked once and saved to `project_config["consensus_threshold"]`. **One** value, applied to both tools: `run()` passes the same threshold to `_load_and_filter` for the NetMHCpan table and for the MHCFlurry table.

The prompt offers `2.0` (strong + weak binders, default), `0.5` (strong only) or a custom value, and those numbers are literals in `prompts.py` — the `config.py` constants below are not read by this step. On an interactive redo the saved value is offered for editing; any other re-run reuses it silently.

## Algorithm: five-phase trace

Audit files are written for each phase under `data/intermediate/{track_id}/consensus/` so the run is fully reproducible.

| Phase | Action | Output |
|---|---|---|
| `0a` | Drop rows with NaN in the percentile column. | `0a_PRED_NET_no_nan.csv`, `0a_PRED_FLURRY_no_nan.csv` |
| `0b` | Apply the percentile threshold (default `≤ 2.0%`). | `0b_PRED_NET_thresholded.csv`, `0b_PRED_FLURRY_thresholded.csv` |
| `1` | Consolidate to one row per peptide: best allele, `{tool}_alleles` (semicolon-joined), `{tool}_num_alleles`. | `1_PRED_NET_consolidated.csv`, `1_PRED_FLURRY_consolidated.csv` |
| `2` | Inner-join on `peptide`: keep only peptides present in *both* tools. | `2_intersection.csv` |
| `3` | Merge per-tool columns into a single table. | `CONSENSUS_{track_id}.csv` |
| Calis | Score every peptide with the vendored Calis 2013 implementation; flag `calis_score > 0` in `calis_immunogenic`. No row is removed. | `CONSENSUS_IMMUNOGENIC_{track_id}.csv` |

Final summary metadata is written to `consensus_audit_summary.json` (per-phase counts, threshold used, Calis allele picked per peptide).

## Outputs

| File | Role |
|---|---|
| `CONSENSUS_IMMUNOGENIC_{track_id}.csv` | Final output: cumulative table feeding `screen_toxicity` / `cluster_epitopes`. Holds **every** Stage-1 peptide, Calis columns included. The name predates the change and now undersells the contents; it is kept because `cluster_epitopes`' fallback, the validation scripts and these READMEs all look for it. |
| `CONSENSUS_VIEW_{track_id}.csv` | Slim per-step view: `peptide`, best allele/percentile per tool, `calis_score` and `calis_immunogenic`. For quick inspection only. |
| `CONSENSUS_{track_id}.csv` | Same peptide set as `CONSENSUS_IMMUNOGENIC`, **before** the Calis columns were added (Stage 1 only). |
| `consensus_audit_summary.json` | Funnel audit: counts at each stage. |

## Output schema (`CONSENSUS_IMMUNOGENIC_{track_id}.csv`)

Column names follow the project-wide convention (prefix-only, English) defined in `utils/naming.py`:

| Column | Meaning |
|---|---|
| `peptide` | Peptide sequence (primary key). |
| `netmhcpan_best_allele` | Best NetMHCpan allele for this peptide (lowest %Rank). |
| `netmhcpan_alleles` | Semicolon-joined NetMHCpan alleles for this peptide. |
| `netmhcpan_num_alleles` | Count of NetMHCpan alleles. |
| `netmhcpan_el_percentile` | Best NetMHCpan EL %Rank. |
| `netmhcpan_el_percentiles_all` | All per-allele NetMHCpan percentiles (semicolon-joined, same order as `netmhcpan_alleles`). |
| `mhcflurry_best_allele` | Best MHCFlurry allele for this peptide. |
| `mhcflurry_alleles` | Semicolon-joined MHCFlurry alleles. |
| `mhcflurry_num_alleles` | Count of MHCFlurry alleles. |
| `mhcflurry_presentation_percentile` | Best MHCFlurry presentation percentile. |
| `mhcflurry_presentation_percentiles_all` | All per-allele MHCFlurry percentiles (semicolon-joined). |
| `calis_score` | Calis 2013 immunogenicity score. Higher is better; `> 0` means "more likely immunogenic than not". |
| `calis_immunogenic` | Boolean: `calis_score > 0`. The old Stage-2 cut, now a column. |
| `calis_allele_used` | HLA allele the Calis scorer was run with, or `default_mask` / `{allele} (default_mask)` when the bound allele is outside the Calis table. |

## Calis 2013 provenance

The file `modules/consensus_filter/predict_immunogenicity.py` is **vendored verbatim** from the IEDB Class I Immunogenicity tool. Its algorithm is the one described in:

> Calis JJA, Maybeno M, Greenbaum JA, Weiskopf D, De Silva AD, Sette A, Keşmir C, Peters B. *Properties of MHC class I presented peptides that enhance immunogenicity.* PLOS Computational Biology. 2013;9(10):e1003266.

The score combines per-position amino-acid contributions weighted by an anchor mask. **Do not modify the body of `predict_immunogenicity.py`**. It is the reference implementation and any deviation breaks comparability with IEDB-published scores. Bug fixes (e.g. Python compatibility) are allowed; algorithm changes are not.

Calis 2013 runs **locally**, from the vendored file — there is no API call. Citation for scoring immunogenicity after presentation:

> Bui H-H, Sidney J, Dinh K, Southwood S, Newman MJ, Sette A. *Predicting population coverage of T-cell epitope-based diagnostics and vaccines.* BMC Bioinformatics. 2006;7:153. (For the broader IEDB workflow rationale.)

## Thresholds

Defined in `config.py`:

| Constant | Value | Used for |
|---|---|---|
| `CONSENSUS_NETMHCPAN_EL_RANK_MAX_PERCENT` | `2.0` | Documents the default. Read only by `utils/demo.py` when it seeds a demo project; the step itself uses the value in `project_config`. |
| `CONSENSUS_MHCFLURRY_PRESENTATION_PERCENTILE_MAX` | `2.0` | **Declared but unused.** Phase `0b` applies the single `consensus_threshold` to both tables. |
| `CONSENSUS_CALIS_IMMUNOGENICITY_SCORE_MIN` | `0.0` | **Declared but unused.** `core.py` tests `calis_score > 0` directly. |
| `IEDB_IMMUNOGENICITY_API_URL` | `http://tools-cluster-interface.iedb.org/tools_api/immunogenicity/` | **Declared but unused, and misleading.** There is no API fallback: `_score_calis` imports the vendored `predict_immunogenicity.Prediction` and never touches the network. |
