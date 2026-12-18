"""Interactive clustering-parameter prompt for cluster_epitopes."""

from rich import box
from rich.panel import Panel

import config
from utils.console import console, is_interactive_session
from utils.project_manager import save_project_config

# ── Parameter prompt ──────────────────────────────────────────────────────────

def _ask_clustering_params(project_name: str, project_config: dict, is_rerun: bool = False) -> tuple:
    """Returns (identity_threshold, clustering_method), prompting once and caching on project_config.
    On a rerun (is_rerun) the saved params are offered for editing instead of reused silently."""
    saved_threshold = project_config.get("cluster_threshold")
    saved_method    = project_config.get("cluster_method")
    if saved_threshold is not None and saved_method is not None:
        console.print(
            f"[dim]  Clustering params (saved): "
            f"method={saved_method}, threshold={saved_threshold}[/dim]"
        )
        if not (is_rerun and is_interactive_session()):
            return float(saved_threshold), str(saved_method)
        console.print(
            "  [cyan][1][/cyan] Keep saved   [cyan][2][/cyan] Change method/threshold"
        )
        try:
            edit_choice = input("> ").strip()
        except EOFError:
            edit_choice = "1"
        if edit_choice != "2":
            return float(saved_threshold), str(saved_method)

    default_threshold = config.CLUSTER_IDENTITY_CUTOFF

    console.print(Panel(
        "[bold]Step 1 of 2: Identity threshold[/bold]\n\n"
        "[dim]Epitopes with pairwise sequence identity ≥ threshold are grouped "
        "into the same cluster. One representative is selected per cluster.[/dim]",
        box=box.ROUNDED, title="Setup: cluster_epitopes", title_align="left",
    ))

    while True:
        try:
            raw_threshold = input(
                f"  Identity threshold (0.0–1.0) [{default_threshold}]: "
            ).strip()
        except EOFError:
            identity_threshold = default_threshold
            break
        if not raw_threshold:
            identity_threshold = default_threshold
            break
        try:
            identity_threshold = float(raw_threshold.replace(",", "."))
        except ValueError:
            # Re-ask rather than fall back to the default: silently clustering at
            # 0.8 when the user asked for something else changes every downstream
            # representative, with nothing on screen to say so.
            console.print("[yellow]  Not a number. Use a dot as decimal separator, e.g. 0.9.[/yellow]")
            continue
        if 0.0 < identity_threshold <= 1.0:
            break
        console.print("[yellow]  Must be > 0 and ≤ 1.[/yellow]")

    # Method panel rendered AFTER threshold is confirmed — bundling them confused users.
    console.print(Panel(
        "[bold]Step 2 of 2: Clustering method[/bold]\n\n"
        "  [cyan][1][/cyan] cluster_break   cohesive clusters, no bridge groupings [bold](recommended)[/bold]\n"
        "  [cyan][2][/cyan] single_linkage  most permissive (IEDB-compatible)\n"
        "  [cyan][3][/cyan] clique          all members pairwise similar (strictest)",
        box=box.ROUNDED, title="Setup: cluster_epitopes", title_align="left",
    ))

    method_choices = {"1": "cluster_break", "2": "single_linkage", "3": "clique"}
    while True:
        try:
            raw_method = input("  Method [1]: ").strip()
        except EOFError:
            clustering_method = "cluster_break"
            break
        if not raw_method:
            clustering_method = "cluster_break"
            break
        if raw_method in method_choices:
            clustering_method = method_choices[raw_method]
            break
        # The method decides how clusters are built, so an unrecognised key must
        # not quietly resolve to the recommended one.
        console.print("[yellow]  Choose 1, 2 or 3.[/yellow]")

    project_config["cluster_threshold"] = identity_threshold
    project_config["cluster_method"]    = clustering_method
    save_project_config(project_name, project_config)

    return identity_threshold, clustering_method


