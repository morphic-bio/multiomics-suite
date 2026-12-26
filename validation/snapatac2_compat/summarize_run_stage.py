"""The stage-by-stage comparisons of several runs side by side, as a Markdown table (one column per run).
usage: summarize.py OUT.md NAME=COMPARE.json [NAME=COMPARE.json ...]"""
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])
runs = [(a.split("=", 1)[0], json.loads(Path(a.split("=", 1)[1]).read_text())) for a in sys.argv[2:]]


def g(x):
    return f"{x:.1e}" if isinstance(x, float) else str(x)


def cell(stage, r):
    if stage not in r:
        return "not in the reference run" if stage in ("peak_calls_per_cluster", "merged_peaks", "peak_matrix", "gene_matrix",
                                                       "rna_markers_by_joint_clusters") else "-"
    d, v = r[stage]["detail"], r[stage]["verdict"]
    if stage == "qc_metrics_per_cell":
        bad = sum(d[k] for k in d if k.endswith("_cells_differing")) + d["imported_flag_differs"]
        return f"identical, {d['cells_compared']:,} cells ({d['imported_suite']:,} imported)" if bad == 0 else f"{bad} values differ"
    if stage == "qc_library_level":
        return "identical" if v == "identical" else "other cells in the run"
    if stage == "cells_passing_the_filters":
        return (f"identical, {d['passing_suite']:,} of {d['cells_before_the_filter']:,}" if v == "identical"
                else f"{d['in_both']:,} in both, {d['only_reference']} only reference, {d['only_suite']} only suite")
    if stage == "selected_tiles":
        return f"identical, {d['suite']:,}" if v == "identical" else f"{d['in_both']:,} of {d['reference']:,} in both"
    if stage in ("atac_spectral_embedding", "joint_embedding"):
        if "largest_difference_signs_aligned" not in d:
            return v
        return (f"{d['components_suite']} of {d['components_reference']} components; {g(d['largest_difference_signs_aligned'])} "
                f"({d['components_with_the_other_sign']} signs)")
    if stage in ("atac_neighbours", "joint_neighbours"):
        return f"the same for {d.get('cells_with_the_same_neighbours', '?'):,} of {d['cells']:,} cells"
    if stage in ("atac_clusters", "joint_clusters", "rna_clusters"):
        same = d["cells_with_the_same_label"]
        if same == d["cells_compared"] == d["cells_reference"]:
            return f"identical, {same:,} of {d['cells_reference']:,} cells ({d['clusters_suite']} clusters)"
        return f"{same:,} of {d['cells_compared']:,} cells; ARI {d['adjusted_rand_index']:.4f} ({d['clusters_reference']} and {d['clusters_suite']} clusters)"
    if stage == "peak_calls_per_cluster":
        return (f"{d['same_interval_summit_score']:,} of {d['calls_reference']:,} ({d['calls_suite']:,} here); "
                f"{d['summit_one_base_later_in_the_suite']} with the summit one base later")
    if stage == "merged_peaks":
        far = d.get("start_differences_of_the_other_rows", [])
        ones = sum(1 for x in far if x == 1)
        rest = [x for x in far if x != 1]
        return (f"{d['same_interval_at_the_same_row']:,} of {d['peaks_reference']:,} at the same row ({d['peaks_suite']:,} here); "
                f"{ones} one base apart" + (f", {len(rest)} by {', '.join(str(x) for x in rest)}" if rest else ""))
    if stage == "peak_matrix":
        if "entries_differing_in_those_columns" not in d:
            return v
        return f"{d['entries_differing_in_those_columns']} entries differ in the {d['columns_in_both']:,} columns both have"
    if stage == "gene_matrix":
        return f"identical, {d['stored_entries_reference']:,} entries" if v == "identical" else v
    if stage == "joint_rna_input_genes":
        return f"identical, {d['genes_suite']:,} genes" if v == "identical" else f"differs ({d})"
    if stage == "rna_genes_after_filter":
        return f"identical, {d['genes_suite']:,}" if v == "identical" else f"{d['in_both']:,} in both of {d['genes_reference']:,} and {d['genes_suite']:,}"
    if stage == "rna_variable_genes":
        return f"identical, {d['suite']:,}" if v == "identical" else f"{d['in_both']:,} in both of {d['reference']:,} and {d['suite']:,}"
    if stage == "rna_pca_embedding":
        if "largest_difference_signs_aligned" not in d:
            return v
        return "identical" if d["values_differing"] == 0 else f"{g(d['largest_difference_signs_aligned'])}; {d['values_differing']:,} of {d['values']:,} values"
    if stage == "rna_neighbours":
        return f"the same for {d['cells_with_the_same_neighbours']:,} of {d['cells']:,} cells"
    if stage == "rna_graph":
        return "identical" if v == "identical" else f"{d['entries_differing']:,} of {d['entries_reference']:,} entries differ"
    if stage == "rna_markers_by_joint_clusters":
        if "scores_differing_at_9_digits" not in d:
            return v
        return (f"{d['rows_reference']:,} rows, {d['scores_differing_at_9_digits']} scores and {d['logfoldchanges_differing_at_9_digits']} "
                f"fold changes differ" + ("" if d.get("same_rows_in_the_same_order_within_each_group") else "; another row order"))
    return v


stages = ["qc_metrics_per_cell", "qc_library_level", "cells_passing_the_filters", "selected_tiles", "atac_spectral_embedding",
          "atac_neighbours", "atac_clusters", "peak_calls_per_cluster", "merged_peaks", "peak_matrix", "gene_matrix",
          "joint_rna_input_genes", "joint_embedding", "joint_neighbours", "joint_clusters", "rna_genes_after_filter",
          "rna_variable_genes", "rna_pca_embedding", "rna_neighbours", "rna_graph", "rna_clusters", "rna_markers_by_joint_clusters"]
lines = ["| stage | " + " | ".join(n for n, _ in runs) + " |", "|---|" + "---|" * len(runs)]
for s in stages:
    lines.append(f"| {s} | " + " | ".join(cell(s, r) for _, r in runs) + " |")
out.write_text("\n".join(lines) + "\n")
print("\n".join(lines))
