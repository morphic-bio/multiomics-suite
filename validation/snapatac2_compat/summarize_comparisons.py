#!/usr/bin/env python
"""One line per step from the tables compare_snapatac2_steps.py writes.
usage: summarize_comparisons.py TABLE.json [TABLE.json ...]"""
import json
import sys
from pathlib import Path


def line(name, d):
    if name == "qc":
        cols = ("n_fragment", "frac_dup", "frac_mito", "tsse")
        parts = [f"imported {d['imported_suite']}/{d['imported_snapatac2']} (differ {d['imported_differs']})"]
        parts += [f"{c} differing {d[c]['cells_differing']} of {d[c]['cells_compared']}" for c in cols]
        parts.append(f"filter_cells {d['filter_cells']['pass_suite']}/{d['filter_cells']['pass_snapatac2']} (differ {d['filter_cells']['cells_differing']})")
        parts.append(f"import order identical {d.get('import_order_identical')}")
        parts.append(f"TSS profile positions differing {d['tss_profile_positions_differing']}; size bins differing {d['fragment_size_bins_differing']}")
        parts.append(f"library TSSe equal {d['library_tsse']['equal']}; overlap fraction equal {d['frac_overlap_TSS']['equal']}")
        return "; ".join(parts)
    if name == "select":
        return f"selected {d['selected_suite']}/{d['selected_snapatac2']}, in both {d['in_both']}, identical {d['identical']}"
    if name in ("spectral", "joint"):
        return (f"components {d['components_suite']}/{d['components_snapatac2']} (computed {d['computed_suite']}, not above 0: {d['negative_among_computed']}); "
                f"eigenvalues max rel diff {d['eigenvalue_max_rel_diff']:.3g}; lowest |r| {d['lowest_abs_r']:.17g}; "
                f"largest diff signs aligned {d['largest_abs_diff_signs_aligned']:.3g} (relative to the component's span {d['largest_rel_diff_signs_aligned']:.3g}); "
                f"other sign in {d['components_with_other_sign']}; restarts {d['record']['restarts']}, products {d['record']['operator_products']}, "
                f"residual {d['record']['largest_residual']:.3g}")
    if name == "knn":
        s = f"rows with the same neighbours {d['rows_with_the_same_neighbours']} of {d['cells']}; shared {d['neighbours_shared']} of {d['entries_snapatac2']}"
        if d.get("structure_identical"):
            s += f"; distances bit-identical {d['distances_bit_identical']} (differing {d['distance_values_differing']}, max {d['distance_max_abs_diff']:.3g}); edge list identical {d['leiden_edge_list_identical']}"
        return s + f"; ties at the last place {d['record']['cells_with_a_tie_at_the_last_place']}"
    if name in ("knnlists", "jointknnlists"):
        return (f"rows with the same neighbours {d['rows_with_the_same_neighbours']} of {d['cells']}; shared {d['neighbours_shared']} of {d['neighbours_total']}; "
                f"distance max rel diff at 9 exported digits {d['distance_max_rel_diff_(9_digits_exported)']:.3g}")
    if name == "genes":
        return (f"genes {d['genes_suite']}/{d['genes_snapatac2']}, names identical {d['gene_names_identical_in_order']}; "
                f"entries {d.get('stored_entries_suite')}/{d.get('stored_entries_snapatac2')}, differing {d.get('entries_differing')}")
    if name == "peaks":
        s = ""
        if "macs3" in d:
            t = d["macs3"]["total"]
            w = d["macs3"]["largest_relative_differences"]
            s = (f"calls {t['rows_suite']}/{t['rows_snapatac2']}, same interval and summit {t['rows_same_interval_and_summit']}; "
                 f"fold/P/q max rel diff {w['signal_value']:.2g}/{w['p_value']:.2g}/{w['q_value']:.2g}; score differing {d['macs3']['score_differing']}; ")
        m = d["merge_peaks"]
        return s + f"merged {m['rows_suite']}/{m['rows_snapatac2']}, in both {m['in_both']}, identical in order {m['identical_in_order']}" + \
            (f", group entries differing {m['group_columns_differing_entries']}" if "group_columns_differing_entries" in m else "")
    if name == "peakmatrix":
        if "peaks_in_both" in d:
            return (f"peaks {d['peaks_suite']}/{d['peaks_snapatac2']}, in both {d['peaks_in_both']}; entries differing in the shared columns "
                    f"{d['entries_differing_in_the_shared_columns']}; totals there {d['total_in_the_shared_columns_suite']:.0f}/{d['total_in_the_shared_columns_snapatac2']:.0f}")
        return f"identical {d.get('identical')}; entries differing {d.get('entries_differing')}; totals {d.get('total_suite')}/{d.get('total_snapatac2')}"
    return json.dumps(d)[:300]


for path in sys.argv[1:]:
    t = json.loads(Path(path).read_text())
    print(f"== {Path(path).name}")
    for k, v in t.items():
        if isinstance(v, dict):
            print(f"  {k}: {line(k, v)}")
