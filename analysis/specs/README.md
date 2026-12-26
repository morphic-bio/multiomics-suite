# Compatibility specs, schema 1

The native CLI can resolve a small, explicit parameter specification without loading
biological data, then execute supported settings through the existing native pipeline:

```bash
multiomics-analyze resolve-spec --spec analysis/specs/seurat-rna-subset.json
multiomics-analyze run --spec analysis/specs/seurat-rna-subset.json \
  --input-h5mu input.h5mu --out-dir fresh-output --threads 8
```

The three JSON examples are **supported parameter subsets**, not transcriptions of
complete tutorials. G7 remains partial: arbitrary graph dimension lists, complete
Signac/SnapATAC2 tutorial runs, and native Seurat RDS ingestion are still outstanding.
RDS support needs a separately tested Seurat object/assay adapter; it is not supplied
by a filename change or by having inspected the MIT rds2cpp parser.

Root fields are `schema_version` (1), `command` (`run` only), `dialect`
(`native`, `seurat`, `snapatac2`), `parameters`, and optional `native`.
In native specs, parameter keys are native CLI flags without `--`. In the other
dialects, `parameters` uses the names in the versioned
[mapping catalog](../data/dialects/mappings-v1.json); `native` permits additional
native flags. Values are nonempty scalars; native list options also accept arrays
of scalars, converted to comma-separated CLI values. Null and nested objects are
unsupported. JSON is limited to 1 MiB. Relative paths use the invocation's working
directory, exactly as direct CLI flags do.

Each supplied unknown parameter, unsupported value and mapping conflict is reported.
An incomplete translation exits nonzero and cannot run. Duplicate keys are rejected.
Resolution validates native option names and combinations but does not open input
matrices or establish biological validity. Unspecified parameters keep native defaults.
CLI overrides take precedence and record both old and new values; they cannot suppress
an unmapped source parameter. Conflicting dialects are rejected.

The run record retains the exact original JSON, mapping version, resolved options,
mapping notes and CLI override audit. The original spec and catalog receive MD5 input
records. This is parameter translation, not a claim of upstream algorithm parity.

| Dialect names (qualified aliases also supported) | Native setting | Boundary |
|---|---|---|
| Seurat `normalization.method=LogNormalize`, `scale.factor` | `rna-norm=shifted-log`, `rna-target-sum` | Native implementation |
| `selection.method=vst`, `nfeatures`, `npcs` | RNA HVG selection and PCA size | Does not select graph-specific dimensions |
| `scale.max` | `rna-pca-clip` | Positive only; native clips both tails, Seurat caps the upper tail; difference is recorded |
| `k.param`, `compute.SNN`, `nn.method=rann` | Per-modality graph k, SNN/kNN, exact search | Annoy and `prune.SNN` unsupported |
| `resolution`, `algorithm=1/4` | Global resolution, Louvain/Leiden | Applies globally; SLM unsupported |
| `RunTFIDF.method=1/2/3/4`, `RunTFIDF.scale.factor` | Native TF-IDF method/scale | Operates on the native peak matrix |
| `RunSVD.n`, `k.nn`, `knn.range` | ATAC LSI components, WNN k/range | Arbitrary `dims.list` unsupported |
| SnapATAC2 `n_comps`, `n_features`, `n_neighbors`, `resolution` | Spectral components, top-count feature cap, graph k/resolution | Native matrix/feature selection; not the full Snap preprocessing procedure |
| SnapATAC2 `min_counts`, `min_tsse` | Fragment/TSSe cutoffs | Metric/input definitions must be comparable |
| Seurat `percent.mt.max`, RNA count/gene minima | Explicit inclusive QC thresholds | Not an arbitrary Seurat subset expression |

Selecting a dialect alone **does not change QC**: the native per-sample median +
3 scaled MAD mitochondrial rule remains. An explicitly supplied fixed mitochondrial
percentage is accepted only in Seurat/SnapATAC2 dialects. The full pipeline record
states actual applied thresholds and cell removals; `cell-filter=none` disables QC.

Upstream method references used to check mappings:
[Seurat FindNeighbors](https://satijalab.org/seurat/reference/findneighbors),
[Seurat ScaleData](https://satijalab.org/seurat/reference/scaledata),
[Signac RunTFIDF](https://stuartlab.org/signac/reference/runtfidf), and the installed
MIT SnapATAC2 2.8.0 API definitions. No scDblFinder implementation was inspected.
