# DOGMA-plex (GEO GSE309834) condition maps

Two small reference tables that decode each DOGMA-plex cell's perturbation. Source
dataset and design: `docs/handoffs/HANDOFF_DOGMAPLEX_GSE309834_20260926.md`.

| file | key | value |
|---|---|---|
| `hto_pair_plate_map.tsv` | unordered hashtag pair (`hto_a`, `hto_b`) | plate 1-40, plate set, donor, dose |
| `celltag_compound_map.tsv` | (`plate_set`, `celltag`) | compound, target class, condition class, well |

Decode rule: hashtag pair → plate → (plate set, dose, donor); then (plate set, CellTag)
→ compound. A CellTag alone is not a compound: the same CellTag labels different
compounds in different plate sets, and the control tags swap between donors
(`Celltag241` is vehicle-stimulated for Donor1 and unstimulated for Donor2;
`Celltag242` the reverse).

## Provenance

Derived 2026-09-26 by `scripts/derive_dogmaplex_condition_maps.py` from:

- the authors' processed AnnData `obs` (`GSE309834_processed_adata.h5ad`, 297,448 cells),
  read remotely with HTTP range requests;
- 3,000,000 lane-1 hashtag spots (`SRR35856181`, authors' library `DP_1`) streamed with
  `fastq-dump -X 3000000 --split-spot`.

`celltag_compound_map.tsv` is the authors' own labelling and agrees with
`GSE309834_Plate_layout.xlsx` on all 596 populated (plate set, CellTag) entries; the
spreadsheet names the vehicle control `STIM`, and lists four wells with no recovered
cells (BI2536 and dBET6 in two plate sets each).

`hto_pair_plate_map.tsv` is **inferred** from lane 1: each plate carries one hashtag
from 01-09 and one plate-set hashtag from {10, 12, 13, 14, 15}; all 40 pairs are
distinct. `lane1_pair_purity` is the fraction of the plate's lane-1 cells (with ≥ 20
hashtag reads) whose top two hashtags are that pair. It is 0.74-0.87 for the
Hashtag15 plate sets, 0.81-0.89 for the other plates carrying Hashtag09, and
≥ 0.93 for the rest, so the weaker tags are Hashtag15 and Hashtag09. Confirm against
the preprint's supplementary Tables S1/S5 before a production run.

## Converted references and run inventory (2026-09-26)

`refs/` contains native references for **277 ADTs, 24 hashtags and 127 CellTags**,
verified against fresh GEO downloads. The original handoff's 276/23 counts were
corrected. `refs/conversion_record.json` records source and output SHA256 values.
All fields are nonempty, CT uses the GFP-end prefix anchor, and `Celtag159` is
preserved. Match CellTags with zero mismatches and retain the ten unused tags as
decoys. `hash_pair_samples.tsv` adapts the inferred plate map to the native
`sample/hash_a/hash_b` schema; it does not add independent map confirmation.

`sra_runs.tsv` is a compact 140-run inventory, grouped by lane/library, from
the 2026-09-26 PRJNA1346700 RunInfo CSV. Acquisition accepts the original CSV;
this TSV is for review. The implementation status and executable examples are
in `docs/handoffs/IMPLEMENTATION_DOGMAPLEX_GSE309834_20260926.md`.
