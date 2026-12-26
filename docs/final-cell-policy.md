# Final cells in 1.1.0

Policy `M0-20261006-final-cells` records the author's 6 October decision.
CAT-ATAC and protein packaging select this run's EmptyDrops rows marked
`is_simple_cell`, in table order, just as DOGMA-plex already does. The selected
barcodes are written to `simple_cells.tsv`; the packaged object and `cells.tsv`
use their canonical barcode identifiers. The packaging record includes the
selection rule, selected count and barcode file checksum.

This changes the final objects and their downstream analyses relative to 1.0.0:
EmptyDrops rescues are no longer included in these two profiles. Processing
outputs, raw matrices and the complete EmptyDrops table remain unchanged.
The multiome profile retains its Solo GeneFull filtered cells.

Final cells come from the run itself. A missing, empty or duplicate simple-cell
set is an error. A CAT-ATAC final cell without its own guide-call row remains an
error; no assignment status is invented for it. Missing ATAC evidence is
represented by a zero-filled row on the same final cell universe.

Frozen processing references remain unchanged. Packaging references for the two
changed profiles must be regenerated from the recorded simple-cell selection,
checked against the Python packaging oracle, and stored separately from their
1.0.0 references. `validation/single_run/test_final_cells.py` checks selection,
order, matrix alignment and invalid inputs on a synthetic fixture.
