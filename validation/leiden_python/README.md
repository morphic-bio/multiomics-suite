# The engines `leidenalg` and `igraph`: labels returned by the Python packages

Files for the tests of the two engines (`analysis/tests/unit/test_leiden_python.cpp`) and the
experiment scripts of the study behind them. The provenance of the engines is recorded in
`analysis/src/leiden_python.PROVENANCE.md`.

- `make_graphs.py OUT_DIR` writes six small graphs as matrices (one line per stored entry): five
  symmetric graphs with weights and one neighbour matrix that is not symmetric.
- `export_partitions.py GRAPH_DIR OUT_DIR` calls `scanpy.tl.leiden` (its default flavor, which is
  leidenalg, and `flavor='igraph'`) and `snapatac2.tl.leiden` on them for resolutions 0.5, 1 and 2
  and seeds 0 to 2 at each function's own number of iterations, and for seeds 0 and 1 with another
  number (`partitions.tsv`, `versions.txt`).
- `make_fixtures.py WORK_DIR OUT.hpp` writes `analysis/tests/unit/leiden_python_fixtures.hpp`.
- `study/` has the experiments that established the rules, each runnable on its own in an
  environment with the packages (`la_*.py`, `rng_fit.py`, `mtstream.py` for leidenalg; `ig*.py` for
  igraph; `q0_docs.py` prints the documentation that was used). The comparisons on neighbour graphs
  and the measurements of the libraries against themselves were run with drivers that read local
  graph files and are kept with the study's outputs.

The files in the repository were written with scanpy 1.11.5, leidenalg 0.12.0, igraph 1.0.0
(python-igraph), SnapATAC2 2.8.0, numpy 1.26.4 and Python 3.11.16. Only public calls of the packages
were used; no source of leidenalg, libleidenalg, igraph or python-igraph was read.
