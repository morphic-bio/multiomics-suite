"""Guide annotations for the independent Python packaging oracle.

Read the declared design, counting reference and ambient-FDR calls. Native
package outputs are never inputs to this decoder. Calls and counts are retained;
mixed or unresolved guide sets receive no perturbation label.
"""
from collections import Counter
import csv
import hashlib
import math
from pathlib import Path
import re


def _rows(path, delimiter, required):
    with Path(path).open(newline="") as stream:
        reader = csv.reader(stream, delimiter=delimiter)
        lines = [row for row in reader if row]
    if len(lines) < 2:
        raise ValueError(f"empty table: {path}")
    header = lines[0]
    if len(set(header)) != len(header) or not set(required) <= set(header):
        raise ValueError(f"invalid table columns: {path}")
    if any(len(row) != len(header) for row in lines[1:]):
        raise ValueError(f"wrong field count: {path}")
    return [dict(zip(header, row)) for row in lines[1:]]


def _safe(value):
    if not value or any(c in value for c in '\t\r\n|"'):
        raise ValueError("empty or invalid guide-design identifier")
    return value


def _barcode(value):
    return _safe(value[:-2] if value.endswith("-1") else value)


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def decode_guide_design(table, reference, calls, cells, output):
    """Write the barcode-keyed observation table and return its audit record."""
    sequences = {}
    for row in _rows(reference, ",", ["sequence"]):
        key = "id" if "id" in row else "name"
        if key not in row:
            raise ValueError("counting reference requires id or name")
        guide = _safe(row[key])
        if guide in sequences and sequences[guide] != row["sequence"]:
            raise ValueError("conflicting reference sequences")
        sequences[guide] = row["sequence"]

    labels, targets, negative_groups, control = {}, set(), set(), None
    design = _rows(table, "\t", ["guide_id", "sequence", "target", "non_targeting", "analysis_control_label"])
    for row in design:
        guide = row["guide_id"]
        if guide in labels or guide not in sequences or row["sequence"] != sequences[guide]:
            raise ValueError("duplicate or mismatched design guide")
        nt, eligible = row["non_targeting"], row.get("eligible_for_tests", "true")
        if nt not in ("true", "false") or eligible not in ("true", "false"):
            raise ValueError("invalid guide-design boolean")
        if eligible == "false":
            if nt != "false" or row["target"] or row["analysis_control_label"]:
                raise ValueError("ineligible guide has a target/control designation")
            label = ""
        elif nt == "true":
            label = _safe(row["analysis_control_label"])
            if control is not None and control != label:
                raise ValueError("inconsistent control labels")
            control = label
            negative_groups.add(_safe(row["target"] or guide))
        else:
            label = _safe(row["target"])
            if row["analysis_control_label"]:
                raise ValueError("targeting guide has a control label")
            targets.add(label)
        labels[guide] = label
    if set(labels) != set(sequences):
        raise ValueError("design must cover every counting-reference guide")
    if not control or not targets or control in targets or targets & negative_groups:
        raise ValueError("targeting and non-targeting labels must be distinct")

    decoded, threshold = {}, None
    for row in _rows(calls, ",", ["cell_barcode", "num_features", "feature_call", "caller", "default_fdr"]):
        if row["caller"] != "ambient-fdr" or not re.fullmatch(r"[0-9]+", row["num_features"]):
            raise ValueError("invalid ambient-FDR guide call")
        count = int(row["num_features"])
        if count > 2**64 - 1:
            raise ValueError("out-of-range guide count")
        q = float(row["default_fdr"])
        if not math.isfinite(q) or not 0 < q < 1 or threshold is not None and q != threshold:
            raise ValueError("invalid or inconsistent guide-call threshold")
        threshold = q
        text = row["feature_call"]
        guides = [] if text in ("", "None", "NA") else text.split("|")
        if len(guides) != count or len(set(guides)) != count or any(g not in labels for g in guides):
            raise ValueError("guide-call IDs/count do not match the design")
        chosen = {labels[g] for g in guides}
        label = next(iter(chosen)) if len(chosen) == 1 and "" not in chosen else ""
        status = ("no_call" if not guides else "unresolved_guide" if "" in chosen
                  else "mixed_target" if len(chosen) > 1
                  else "non_targeting" if label == control else "single_target")
        barcode = _barcode(row["cell_barcode"])
        if barcode in decoded:
            raise ValueError("duplicate guide-call barcode")
        decoded[barcode] = (text if guides else "", count, label, status)

    selected = [_barcode(str(cell)) for cell in cells]
    if len(set(selected)) != len(selected) or any(cell not in decoded for cell in selected):
        raise ValueError("duplicate final cell or missing guide-call row")
    output = Path(output)
    counts = Counter()
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["barcode", "guide_call", "guide_count", "guide_target", "guide_assignment_status"])
        for cell in selected:
            writer.writerow([cell, *decoded[cell]])
            counts[decoded[cell][3]] += 1
    record = dict(schema="multiomics-guide-design/1", cells=len(selected), control=control,
                  target_column="guide_target", caller="ambient-fdr", default_fdr=threshold,
                  assignment_counts=dict(sorted(counts.items())))
    ineligible = sum(label == "" for label in labels.values())
    if ineligible:
        record.update(ineligible_guides=ineligible, ineligible_guide_policy="Retain counts and calls; any cell with an ineligible guide is unlabelled, including co-calls with verified guides")
    record.update(no_call_and_mixed_target="Unlabelled; retained in the object, excluded from perturbation analysis with unlabelled_cells=drop",
                  guide_to_target=str(table), guide_to_target_sha256=_sha(table),
                  feature_reference=str(reference), feature_reference_sha256=_sha(reference),
                  own_calls=str(calls), own_calls_sha256=_sha(calls), observation_table=str(output))
    return record
