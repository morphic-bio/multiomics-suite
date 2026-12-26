# Tn5 shift conventions in this stack

Short record of who applies which Tn5 shift where, so nobody has to re-derive this during a benchmark.

## The two conventions

- `+4 / -5` — Cell Ranger ARC, Cell Ranger ATAC, chromap default, most ATAC-seq fragment pipelines. Matches the Buenrostro 2013 9-bp Tn5 duplication.
- `+4 / -4` — ChromBPNet input convention (symmetric shift). Used when 5' ends are piped into model training / inference.

The two are `1 bp` apart on the minus-strand 5' end.

## Where each is applied in the morphic pipeline

- **Fragment level (`atac_fragments.tsv.gz` / chromap `fragments.tsv`)**: `+4 / -5`.
  - ARC does this internally during `cellranger-arc count`.
  - Chromap-suite (`/data/Chromap-suite`) applies it when `--Tn5-shift` is set. Offsets are now configurable via `--Tn5-shift-mode {classical|symmetric}`: `classical` = `+4 / -5` (default; matches ARC; equivalent to passing `--Tn5-shift` alone), `symmetric` = `+4 / -4` (ChromBPNet). The offsets live on `MappingParameters.Tn5_forward_shift` / `Tn5_reverse_shift` and are passed through `Mapping::Tn5Shift(fs, rs)`. See the fork `CHANGELOG.md` / `FORK.md` for details.

- **BAM level**: **no Tn5 shift is applied** by either tool.
  - ARC's `atac_possorted_bam.bam` stores raw BWA-MEM coordinates. Verified against `atac_fragments.tsv.gz`: a fragment at `chr1:96571-96624 (strand=-)` corresponds to raw read-pair positions `pos0=96567` (forward, CIGAR `49M`) and `pos0=96579` (reverse, CIGAR `50M`); applying `+4 / -5` recovers exactly `96571-96624`.
  - Chromap's SAM/BAM path intentionally no-ops `Tn5Shift()` with a source-level comment: [`sam_mapping.h:220-223`](/data/Chromap-suite/src/sam_mapping.h#L220-L223) — "We don't support Tn5 shift in SAM format because it has other fields that depend [on] mapping position." Same no-op in `pairs_mapping.h:55-58`. The fork's new `BamSorter` inherits this because it operates on the same `bam1_t*` records.
  - Consequence: BAMs from the two tools sit in the same raw-aligner coordinate space and are directly comparable on CIGAR / MAPQ / flags / mate positions without any Tn5 bookkeeping. Any cut-site bigwig built from the BAM has to apply the shift itself; this is an aligner-agnostic ATAC-BAM fact, not a Chromap quirk.

- **BigWig level (cut-site tracks for ChromBPNet)**: `+4 / -4`.
  - Applied *on top of* the existing `+4 / -5` fragments, as a `+0 / +1` post-hoc adjustment on the minus-strand 5' end.
  - Defined in [`/data/morphic-atac-seq/runChromap.sh`](/data/morphic-atac-seq/runChromap.sh) (`PS=4 MS=-4` awks around lines 272, 299, 383) and [`/data/morphic-atac-seq/legacy/helpers_copy/reads_to_bigwig.py`](/data/morphic-atac-seq/legacy/helpers_copy/reads_to_bigwig.py) (line 111: `plus_shift_delta, minus_shift_delta = 4-plus_shift, -4-minus_shift`).

## Why this matters for the ARC comparison

- For fragment-level ARC↔Chromap concordance (the current benchmark), **no Tn5 change is needed**. Both sides already emit `+4 / -5`. The MT drop is what closes the precision gap.
- For downstream model input, the bigwig `+4 / -4` shift stays as-is — it's specific to ChromBPNet, not to Cell Ranger.

## Cell Ranger compatibility flag — what it should and should not do

Based on the evidence (see `plans/2026-04-21-multiomic-runbook.md` — "Scope A/B/C" table):

- **Drop `chrM` fragments** from Chromap's `fragments.tsv`. This alone takes cells-only Jaccard from `0.9426` → `0.9626` and precision from `0.9663` → `0.9873`. ARC declares `chrM` as `non_nuclear_contigs` in its `reference.json` and drops it unconditionally; Chromap has no such concept.
- **Restrict to `primary_contigs`** (listed in `reference.json`). Adds only `+0.0012` Jaccard / `+0.0011` precision beyond the MT drop, but it is the exact ARC policy.
- **Do not change the Tn5 offsets.** They are already `+4 / -5` at the fragment level, matching ARC.

The flag would therefore be a contig-filter convenience, not a Tn5 override. If someone wants the flag to also emit `+4 / -4` fragments for ChromBPNet purposes, that's a separate concern from ARC compatibility and should be named differently.
