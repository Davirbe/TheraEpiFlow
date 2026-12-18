# cluster_epitopes

Groups the screened epitopes into sequence-similarity clusters using pairwise global alignment and NetworkX graph algorithms. Every peptide that reached this point is clustered, `Toxin`-labelled ones included — see Input.

## What it does

For every pair of peptides the step computes a sequence identity score via Biopython global alignment (`match=1, mismatch=0, gap=0`). Identity is normalized by `max(len_a, len_b)`, matching the definition used by the IEDB Cluster Analysis Tool.

Three clustering methods are available:

| Method | How it works | When to use |
|---|---|---|
| `cluster_break` **(default)** | Starts from connected components (same as single_linkage), then iteratively removes the minimum-weight edge from any component whose average intra-cluster similarity falls below the threshold. | Best biological relevance: avoids bridge groupings where peptides with distinct TCR contact patterns end up in the same cluster. |
| `single_linkage` | Connected components of the threshold graph. Peptide A and C join the same cluster if B is similar to both, even if A and C are not directly similar. | IEDB-compatible results; most permissive. |
| `clique` | Each peptide is assigned to the largest maximal clique it belongs to. Every member must be pairwise similar above the threshold. | Strictest: guarantees all members are mutually similar; may over-fragment large groups. |

**Default identity threshold: 80% (0.8)**, from `config.CLUSTER_IDENTITY_CUTOFF` (read by `prompts.py`). Asked once, then saved to `project_config` and reused; an interactive `[r] redo` offers it for editing. A value that is not a number, or that falls outside `(0, 1]`, is re-asked rather than replaced by the default.

## Code layout

Split by responsibility (one role per file):

| File | Responsibility |
|---|---|
| `step.py` | `ClusterEpitopesStep` orchestration: `run` and `describe_outputs` |
| `core.py` | Input resolution, pairwise similarity matrix, the three clustering algorithms |
| `io.py` | CLUSTER XLSX writer |
| `prompts.py` | Interactive clustering-parameter selection |
| `__init__.py` | Facade that re-exports `ClusterEpitopesStep` |

`core.py` is pure compute (NetworkX, NumPy, Biopython `PairwiseAligner`) with no XLSX and no prompts.

## Input

First file found in this order:

1. `intermediate/{track_id}/toxicity/TOXICITY_ALL_{track_id}.csv` (preferred, post-toxicity)
2. `intermediate/{track_id}/consensus/CONSENSUS_IMMUNOGENIC_{track_id}.csv` (fallback, when the toxicity step failed)

`ALL` is preferred over `SAFE` because toxicity annotates rather than filters: peptides
labelled `Toxin` stay in the table, carrying their score, for the user to judge.

## Output

| File | Contents |
|---|---|
| `clusters/CLUSTER_{track_id}.csv` | Input rows plus `cluster_id`, `cluster_method`, `cluster_size`. Feeds `select_representatives`. |
| `clusters/CLUSTER_{track_id}.xlsx` | Same rows sorted by `cluster_id`, colour-coded (see below). |
| `clusters/CLUSTER_VIEW_{track_id}.csv` | Slim per-step view: `peptide, cluster_id, cluster_size, cluster_method`. |
| `clusters/CLUSTER_AUDIT_{track_id}.json` | Run metadata: input, threshold, method, n_clusters, n_singletons. |

### XLSX colour scheme

| Colour | Hex | Meaning |
|---|---|---|
| Light grey | `D3D3D3` | Header row |
| White / light blue | `FFFFFF` / `EAF3FF` | Alternating bands, one shade per cluster, so adjacent clusters are easy to tell apart |
| Light orange | `FFE4B5` | `cluster_id` column |
| Pink | `FFB6C1` | `cluster_size` column |

The cumulative CSV is the input for `select_representatives`.

## Parameters

Asked once per project and saved to `project_config.json`:

- `cluster_threshold`: identity cutoff, `(0, 1]`, default `0.8` (`config.CLUSTER_IDENTITY_CUTOFF`)
- `cluster_method`: `cluster_break`, `single_linkage`, or `clique` (default `cluster_break`)

Both prompts re-ask on an answer they cannot use: a non-numeric threshold, one outside `(0, 1]`, or a method key other than 1/2/3. Pressing Enter takes the default. In non-interactive mode (stdin not a tty) `input()` raises `EOFError` and both defaults apply automatically.

## Why cluster_break is the default

pMHC-TCR recognition is highly sensitive to anchor position differences. A "bridge" peptide (one that shares one end with group A and the other end with group B) could link two functionally distinct epitopes in single_linkage clustering. `cluster_break` prevents this by enforcing cohesion at the cluster level, not just at the edge level.

## Console output

A Rich table shows:
- Multi-member clusters (2+ members)
- Singletons (1-member clusters)
- Total clusters formed

## References

Software and method:

- Biopython `PairwiseAligner`: Cock PJA et al. *Biopython.* Bioinformatics. 2009;25(11):1422–1423.
- NetworkX: Hagberg AA, Schult DA, Swart PJ. *Exploring network structure, dynamics, and function using NetworkX.* SciPy 2008.
- Percent-identity definition follows the IEDB Cluster Analysis Tool (Dhanda SK et al., IEDB Analysis Resource).
