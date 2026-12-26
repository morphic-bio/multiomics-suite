# The scanpy-style RNA chain: validation scripts

The library reproduces the RNA chain of scanpy 1.11.5 with every function at its defaults
(`analysis/include/msa/scanpy_rna.hpp`, `numpy_random.hpp`, `pynndescent.hpp`; METHODS.md, last
section). These scripts write what the Python packages return and compare the library with it,
step by step on identical inputs. The library is reached through the probe
`msa_scanpy_compat_probe` (`analysis/tests/scanpy_compat_probe.cpp`).

Environment of the reference files: scanpy 1.11.5, anndata 0.10.9, numpy 1.26.4, scipy 1.17.1,
scikit-learn 1.9.1, scikit-misc 0.5.2, numba 0.67.0, umap-learn 0.5.12, pynndescent 0.6.0,
pandas 2.1.1, statsmodels 0.15.0, on an x86-64 processor with AVX2 and FMA and without AVX-512.
Python is needed for the scripts only; the library never calls it and never reads a package's
output.

| script | what it does |
|---|---|
| `export_scanpy_rna.py` | runs scanpy's chain on counts (an `.h5mu` modality, a 10x-format `.h5` matrix or an `.h5ad`) for several seeds and writes every step as `.npy`, with `counts.h5ad` for the probe |
| `export_scanpy_neighbors.py` | runs scanpy's `neighbors` on a given or a synthetic embedding for several seeds; for 8,192 cells or more also the forest's leaves and pynndescent's lists from a direct call with scanpy's arguments |
| `compare_scanpy_rna.py` | one row per quantity: values compared, values that are not bit-identical, largest difference; lists, graph and marker rows item by item |
| `check_pynndescent.py` | leaves, lists and distances of the approximate search against the package |
| `check_numpy_random.py` | every routine of the generator against numpy on many seeds and sizes |
| `check_numpy_argsort.py` | the port of numpy's default argsort on arrays with many equal values |
| `compare_suite_options.py` | how far the suite's existing options are from scanpy's rules (for the wiring) |
| `compare_reference_run.py` | the library, given only the counts of the kept cells and genes, against the exported tables of a finished run of the Python reference chain |
| `make_reference.py` | writes `analysis/tests/python/scanpy_compat/`, the reference files of the test `scanpy_compat` |
| `print_unit_test_values.py` | prints the expected values of the unit tests |
| `npy_to_raw.py` | writes an `.npy` array as the raw file the probe reads |
| `export_scanpy_scale_clip.py` | scanpy's chain with `scale(max_value=CLIP)` on the counts of an `.h5ad`, written with the file names of `export_scanpy_rna.py`; the reference of `run --rna-pca-scale yes --rna-pca-clip CLIP` |
| `make_reference_run.py` | writes the reference files of the test `scanpy_run_compat` that the library test does not have: the chain without scale and with `scale(max_value=3)` on the constructed counts |
| `make_reference_leiden_run.py` | writes the label files of the test `scanpy_leiden_run`: scanpy's `leiden()` with both backends (leidenalg 0.12.0, igraph 1.0.0) and SnapATAC2's `leiden()` on scanpy's graph of the constructed counts with `scale` |
| `export_scanpy_leiden_labels.py` | scanpy's `leiden()` on the graphs of an export, the default call and the tutorial's (`flavor="igraph"`, `n_iterations=2`), each seed on its own graph |
| `compare_leiden_run.py` | one run stage with the scanpy values against a finished run of the Python reference chain for the same seed: what is identical upstream of the clusters, the clusters cell by cell, the marker table on the run's own clusters, and scanpy's call on the run's own graph |
| `compare_leiden_export.py` | the same for a run on the counts of an export (the approximate search), against the labels of `export_scanpy_leiden_labels.py` |
| `leiden_yardsticks.py` | scanpy against itself for two seeds on one graph, and which part of the difference between the run's graph and the chain's (the stored entries, the weights) changes the labels of a seed; reads runs named `seedN_TAG` and `seedN_TAG_igraph2` |
| `compare_run_settings.py` | two run stages of one command and seed under two settings (number of threads, `OPENBLAS_CORETYPE`): tables byte for byte, embedding, distances, graph and labels value for value |

The run stage reaches the library through `--rna-compat scanpy`, `--cluster-compat scanpy`,
`--marker-compat scanpy` and their single options. Its outputs are compared with the same
exports: `export_scanpy_rna.py` writes `counts.h5ad`, which is the run's `--input-h5ad`, and with
`--no-scale-chain` it writes the chain the values stand for (pca on the log-normalized values).

## Typical use

```
python export_scanpy_rna.py --out EXPORT --h5mu sample.h5mu --mod rna --cells kept_cells.txt --seeds 0,1,2,3,4,5
msa_scanpy_compat_probe mode=chain out=CHAIN counts=EXPORT/counts.h5ad
python npy_to_raw.py EXPORT/pca_seed0.npy EXPORT/pca_seed0.f32 float32
msa_scanpy_compat_probe mode=neighbors out=NN emb=EXPORT/pca_seed0.f32 n=CELLS d=50     # search=pynndescent seed=0 from 8,192 cells
python npy_to_raw.py EXPORT/labels.npy EXPORT/labels.i32 int32
msa_scanpy_compat_probe mode=markers out=TTEST counts=EXPORT/counts.h5ad labels=EXPORT/labels.i32 groups=G
python compare_scanpy_rna.py --export EXPORT --chain CHAIN --neighbors NN --seed 0 --markers-ttest TTEST
```

The number of numba threads of the Python process is recorded in `EXPORT/record.json`. scanpy
adds each gene's values in that many partial sums; the probe's `stripes=` argument takes the same
number. With single-precision values of a few thousand cells the sums are exact and the number
does not matter (measured: one and four threads give identical files on the PBMC data set);
`make_reference.py` writes a matrix on which it does.

## Reference files of the test

```
NUMBA_NUM_THREADS=1 python make_reference.py ../../analysis/tests/python/scanpy_compat
NUMBA_NUM_THREADS=4 python make_reference.py ../../analysis/tests/python/scanpy_compat   # stripes4.tsv, digests_threads4.tsv
```

The inputs are constructed in `analysis/tests/python/scanpy_compat_inputs.py` from numpy's legacy
generator. Values the library reproduces bit for bit are stored as SHA-256 digests of the arrays
(`digests.tsv`); the tables next to them are for reading and for the quantities compared with a
tolerance (the standardized variance of `seurat_v3`, the embedding, P values).

## Results

See the last section of `analysis/METHODS.md` for the tables on the PBMC 3k multiome and the
CAT-ATAC RNA counts.
