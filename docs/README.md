# Documents

- [Architecture](ARCHITECTURE.md): the stages of a run, the components and how they are joined.
- [Guide-to-target design](guide-target-design.md): the guide table of a CRISPR screen.
- [Final cell policy](final-cell-policy.md): which barcodes a run keeps as cells.
- Release notes: [1.2.2](RELEASE_NOTES_v1.2.2.md), [1.2.1](RELEASE_NOTES_v1.2.1.md), [1.2.0](RELEASE_NOTES_v1.2.0.md), [1.1.0](RELEASE_NOTES_v1.1.0.md),
  [1.0.0](RELEASE_NOTES_v1.0.0.md), [0.10.0](RELEASE_NOTES_v0.10.0.md), [0.9.0](RELEASE_NOTES_v0.9.0.md).
- `examples/zhao/`: the experiment file and design tables of a high-multiplicity screen.
- `qc/`: the quality-control figures.
- `contracts/`, `architecture/`, `design/`, [the libchromap contract](LIBCHROMAP_CONTRACT.md),
  [the permit controller contract](permit_controller_contract.md) and
  [the analysis build interface](ANALYSIS_BUILD_INTERFACE.md): interfaces between the components and
  design documents, for developers.
- `legacy/`: notes on conventions of earlier tools.
- The methods of the analysis layer are in [`analysis/METHODS.md`](../analysis/METHODS.md).

## What this repository leaves out

Documents and code comments name files under `provenance/`, `releases/`, `plans/`,
`docs/handoffs/`, `docs/runbooks/`, `docs/datasets/` and `validation/analysis_layer/`, and some under
`validation/single_run/`, that are not here. They are development records: build and run
receipts, gate reports, handoff notes and run instructions for the development machines.
The scripts under `validation/` that wrote the reference values of the tests are included.

Absolute paths that begin with `/data` in scripts, tests and documents describe the layout of
the development machine, with its data root written as `/data`. They are defaults that an
option or an environment variable replaces, or they say where a development run was made.
No such path is needed to build or run the program.
