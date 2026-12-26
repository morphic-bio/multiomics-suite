# The engines `leidenalg` and `igraph`: provenance, scope and limits

Record of 2026-10-13 for `leiden_leidenalg012.hpp`, `leiden_igraph10.hpp` and the parts of
`leiden_reference.cpp` that call them (`LeidenScheme::Leidenalg` of `leiden_reference()`, and
`leiden_igraph()`).

## What the engines are

For a seed, each engine returns the labels a Python package returns on the same graph. Neither links,
includes or calls leidenalg, igraph or Python.

| engine | the call it returns the labels of | library |
|---|---|---|
| `leidenalg` | scanpy 1.11.5 `sc.tl.leiden()` at its defaults | leidenalg 0.12.0 |
| `igraph`, as SnapATAC2 calls it | SnapATAC2 2.8.0 `snap.tl.leiden()` at its defaults | igraph 1.0.0 |
| `igraph`, as scanpy calls it | scanpy 1.11.5 `sc.tl.leiden(flavor="igraph", n_iterations=2)` | igraph 1.0.0 |

**No source of leidenalg, libleidenalg, igraph or python-igraph was read, searched, copied or
translated, and nothing was written from memory of such source.** Only their documentation (what
`help()` and `inspect.signature` print), their public interfaces and the values they return were used.
Two Python tracebacks raised by mistaken calls during the study each printed one or two lines of
leidenalg's Python wrapper (the line that raised); nothing was taken from them.

## The calls, from the readable callers and from running them

- **`sc.tl.leiden()`** (scanpy, BSD-3-Clause; `scanpy/tools/_leiden.py`, `scanpy/_utils`): the matrix is
  `obsp['connectivities']` (symmetric, single precision). `get_igraph_from_adjacency(adjacency,
  directed=True)` makes a directed graph with one arc per stored entry that is not zero, in row-major
  order, so every pair has an arc each way. The call is `leidenalg.find_partition(g,
  leidenalg.RBConfigurationVertexPartition, weights = the stored weights as float64, n_iterations = -1,
  resolution_parameter = 1, seed = random_state)`; the default `random_state` is 0. The labels are the
  library's `membership` as strings. A negative `n_iterations` means "until an iteration in which
  there was no improvement" (the library's documentation). scanpy's own function and the direct call
  gave the same labels (40 of 40 runs on two graphs), and both gave the labels of the files five
  reference runs had written.
- **`sc.tl.leiden(flavor="igraph", n_iterations=2)`** is the call of scanpy's tutorial "Preprocessing and
  clustering" (documentation of 1.11.x; its second call there leaves `n_iterations` at -1), and the
  warning the default flavor prints names it as the future default ("To achieve the future defaults
  please pass: flavor="igraph" and n_iterations=2. directed must also be False"). The graph is
  undirected with one edge per stored entry, so every pair is joined by two edges, each with the
  stored weight. The call is `g.community_leiden(objective_function="modularity", weights="weight",
  resolution=1, n_iterations=2)`, with igraph's defaults otherwise (`beta` 0.01), inside
  `set_igraph_random_state(random_state)`, which hands igraph the generator object
  `_RNGIgraph(random_state)`: `getrandbits(k)` is `RandomState(seed).tomaxint() & (2^k - 1)`,
  `random()` is `RandomState(seed).random()`. The labels are igraph's `membership`.
- **`snap.tl.leiden()`** (SnapATAC2, MIT; `snapatac2/tools/_clustering.py`, `snapatac2/_utils.py`):
  the matrix is `obsp['distances']` of `snap.pp.knn` (50 neighbours per cell, not symmetric).
  `get_igraph_from_adjacency` makes an undirected graph with one edge per stored entry that is not
  zero, so mutual neighbours are joined by two edges. With `weighted=False` (the default) no weights
  are passed. `random.seed(random_state)` and `igraph.set_random_number_generator(random)` make
  Python's `random` module igraph's generator, and the call is
  `gr.community_leiden(objective_function="modularity", weights=None, resolution=1, beta=0.01,
  initial_membership=None, n_iterations=-1)`. Clusters are then numbered by decreasing size, equal
  sizes by first cell (`Counter(groups).most_common()`), and clusters under `min_cluster_size` = 5
  cells get the label `-1`. Its other settings (`use_leidenalg=True`, the objective functions
  `'CPM'` and `'RBConfiguration'`, `weighted=True`) are not covered by an engine.

## Where each part comes from

**Translated from MIT code.** The network and clustering structures, fast local moving from a queue,
local merging, subnetworks, aggregation and the structure of an iteration are the networkanalysis
package's (CWTS, Leiden University; release 1.3.0; MIT), translated from Java
(`src/community_leiden.hpp`, recorded in `VENDORED.txt` there). The two
headers hold adapted copies of two of its functions: `leidenalg012::local_moving` (fast local moving
with rules 2, 3 and 8 below) and `igraph10::local_merging` (local merging with rule 4 below).

**Written from published algorithms.** MT19937 and its two initialisations (Matsumoto and Nishimura;
the routine for an array of 2002) and the multiply-shift method for an integer below a bound with
rejection. numpy's `RandomState` is the suite's own (`numpy_random.cpp`, written from numpy's BSD
source earlier).

**Established from the libraries' documentation and by running them**, with the experiment that
established each rule. The scripts are in `validation/leiden_python/study/`; the comparisons on
neighbour graphs were run with drivers kept with the study's outputs.

### leidenalg 0.12.0 (python-igraph graph objects of igraph 1.0.0)

| Rule | How it was established |
|---|---|
| 1. Random numbers: MT19937 with standard seeding from the low 32 bits of the seed, a seed of 0 replaced by 4357; an integer below b is floor(draw x b / 2^32) with the draws rejected that would make it uneven; a permutation is a Fisher-Yates shuffle from the last position down. | `la_order.py`, `rng_fit.py`: perfect matchings under the Constant Potts Model give the visiting order of `move_nodes` for a seed; 60 of 60 orders (6 to 32 vertices, seeds 1 to 12) equal this shuffle, with or without rejection, and no other of 40 generic candidates does. Rejection: on two graphs of 2,822 vertices seed 18 has one rejected draw, and the full run equals the library with rejection and not without (100 of 100 against 99 of 100 seeds on each). Seeds (`la_seed0.py`): 0 gives the stream of 4357; 2^32 gives the stream of 0; negative seeds wrap. |
| 2. Local moving is the package's, with the empty cluster looked at after the neighbouring clusters; among equal gains the first met wins; a vertex moves only for a gain above 10 x 2^-52. | `la_ties.py`: a vertex with the same gain for a neighbouring and for an empty cluster joins the neighbour; between two neighbouring clusters with the same gain it joins the one of the lower-numbered neighbour, whatever the cluster numbers (80 of 80). `la_eps2.py`: a pair of vertices whose merge gains j x 2^-52 is merged by `move_nodes` for j = 11 to 14 and never for j = 0 to 10. |
| 3. Numbering: after every local moving and every refinement, by decreasing size (original vertices), then decreasing number of vertices of the level, then the number before; a vertex leaving for an empty cluster takes the lowest unused number. | `la_renumber.py`, `la_renumber2.py`: `renumber_communities()` on 300 random memberships and on 400 with vertex sizes follows this key and no other of four. `la_renumber4.py`: `move_nodes` renumbers when nothing moves. `la_renumber3.py`: five constructed cases place the new cluster of a leaving vertex as the lowest unused number does. |
| 4. Refinement: one permutation of the level's vertices; a vertex still alone has one candidate entry per arc end to a vertex of its own cluster, in increasing order of that vertex (two per neighbour on a graph with arcs both ways, two for its own loop arc); no entry, no draw; a first integer below (entries + 1) that is zero leaves it; a second integer below the number of entries takes one (none for a single entry); its own entry leaves it; otherwise it joins that neighbour's refined cluster when the gain is not negative. | The attribute `refine_consider_comms` of a new `Optimiser` reads 4 (`RAND_NEIGH_COMM`; the docstring names another value), and `merge_nodes_constrained` returns the same with it set to 4 and other partitions with 2 (`la_refine_explore1` in the study's outputs). `la_counter.py` counts the draws an `Optimiser` has consumed (the next shuffle is compared with every stream position); `la_refine_draws.py`, `la_refine_pair.py`, `la_refine_pair2.py`: a vertex without a neighbour in its cluster draws nothing, a pair merges when the draw is at or above 1/2, with arcs both ways at or above 1/3 and a second draw follows. `la_refine_model.py`: the rule equals `merge_nodes_constrained` on 1,800 of 1,800 random graph-seeds (undirected, arcs both ways, directed; one and three clusters), the only one of 32 variants that does in all six classes; `la_refine_model2.py`: loops count as two entries (800 of 800; one entry or none fail), parallel arcs one each (800 of 800). `la_accept.py`, `la_eps2.py`: a gain of exactly 0 is accepted, any negative gain is not. |
| 5. Aggregation on the refined clusters numbered by rule 3; a loop arc only for a cluster with internal arcs; the non-refined clusters start the next level; neighbours of an aggregate vertex in increasing order. | `la_refine_model2.py`, `la_accept.py`: the graph `aggregate_partition` returns (public attributes) is directed with one arc per ordered pair of clusters and one loop arc per cluster that has internal arcs, none for a single vertex. Numbering and order: with them every step of the library rebuilt from its documented single steps equals the engine (next rule). |
| 6. Every level is refined after local moving; an iteration ends when a refinement merges nothing. | The library rebuilt from `move_nodes`, `merge_nodes_constrained`, `aggregate_partition` and `from_coarse_partition` with this end equals `find_partition` (50 of 50 runs on five neighbour graphs, four with weights), and the partition after every single step of it equals that of the study's engine with rules 1 to 7: 4,504 of 4,504 steps. |
| 7. Iterations: a positive number as given; negative, until an iteration moves no vertex. | The library's documentation; 1, 2 and 5 iterations: 120 of 120 runs on two graphs. |
| 8. The gain is evaluated as new - old with old = ((w_own + L) + (w_own + L)) - ((k K_own + k K_own) g) / m and new = ((w + w) + 2L) - ((k (K + k) + k (K + k)) g) / m (w edge weight to the cluster, k vertex weight, L loop weight, K cluster weight with the vertex counted in its own, g resolution, m total weight). | `la_diff_fit.py`, `la_diff_fit2.py`: this expression, built from the values the partition object returns through its documented accessors, equals `diff_move` bit for bit in 2,400 of 2,400 gains on graphs with arcs both ways and 3,600 of 3,600 on aggregate graphs with loops; the form with the vertex taken out first equals it in 1,110 of 2,400. With rule 8 and the smallest gain of rule 2 the constructed graphs with unit weights went from 1,273 to 1,280 of 1,280. |

### igraph 1.0.0 `Graph.community_leiden`, objective "modularity"

igraph draws from a generator object given to `igraph.set_random_number_generator` (a public
interface, and what both callers use). An object that records every request, and can hand out chosen
values, shows the whole stream; a model of the algorithm has to make the same requests in the same
order, which locates a wrong rule at the first request that differs (`igtools.py`, `igmodel.py`).

| Rule | How it was established |
|---|---|
| 1. igraph asks for 32-bit words (`getrandbits(32)`; `randint(0, 2^32 - 1)` if the object has no `getrandbits`) and reals (`random()`). An integer below b is floor(word x b / 2^32) with rejection; shuffle from the last position down. | `ig_log1.py`. `ig_shuffle.py`: a star under the Constant Potts Model shows the vertex visited first; with chosen words, 366 of 366 runs equal this shuffle (with or without rejection); the best of 70 other candidates equals 47 of 370. `ig_crafted.py`: a word of 0 or 2863311531 for a bound of 6 makes igraph ask for one more word, as rejection below 2^32 mod b does; neighbouring words do not. |
| 2. Local moving is the package's fast local moving, unchanged: the empty cluster keeps a tie with a neighbouring cluster. | `ig_crafted.py` (b); the fits below. |
| 3. After local moving the clusters are numbered by first appearance; if every vertex of the level is alone the iteration ends, and at an aggregate level what that local moving moved is dropped, though it counts as a move for rule 8. | `ig_pattern.py`: the requests on stars and cliques show the cluster order (a cluster is refined at the place of its first vertex) and the end of an iteration. `ig_iter1.py`, `ig_fit3.py`: igraph's state after one iteration lacks exactly the moves an aggregate level made before ending with every vertex alone; with the rule 200 of 200 random graphs agree, without it 198. `ig_stop.py`: igraph goes on iterating after such an iteration. |
| 4. Refinement cluster by cluster: the package's local merging, with `exp()` itself, no draw when the sum overflows, a real drawn for a cluster of one vertex, refined clusters numbered by first appearance. | `ig_pattern.py`: one real per single-vertex cluster. `ig_fit2.py`: with the package's approximation of exp only 158 of 200 request sequences are igraph's, without a draw for single vertices 55, with clusters in order of number 56. The gain enters exp() in units of edge weight: the sum overflows for gains above about 7.1 at beta 0.01, and igraph then asks for no real. |
| 5. Aggregation on the refined clusters, neighbours in increasing order, the non-refined clusters as the start of the next level. | The fits below (the package's rules). |
| 6. Objective: vertex weights are the summed weights of incident edges, parallel edges added; resolution divided by the total. | The fits below on graphs with parallel edges and with weights. |
| 7. Labels: the numbers of the last level, handed down. | `ig_fit1.py`: labels by first appearance fail in 4 of 300. |
| 8. Iterations: positive as given; negative until an iteration in which no local moving moved a vertex. | `ig_stop.py`, `ig_fit1.py` (a case that needs six iterations where "the labels repeat" and "nothing kept moved" stop after two). |
| 9. The callers' generator objects: Python's `random` after `random.seed(seed)`; scanpy's `_RNGIgraph(seed)`. | `ig_generators.py`: MT19937 initialised by an array of the seed's 32-bit pieces, a word one output, a real from two (16 of 16 seeds, 3,000 calls each); `RandomState(seed)`, a word the low bit of one output above the upper 31 bits of the next, a real from two (10 of 10 seeds). |

The fits: the model with these rules against igraph with the same generator values, labels and
the whole sequence of requests equal: 300 of 300 random graphs (`ig_fit1.py`: 5 to 40 vertices,
weights or none, resolutions 0.5, 1, 2, 1, 2 or until stable), 200 of 200 with parallel edges and
neighbour matrices that are not symmetric (`ig_fit2.py`: up to 60 vertices), and with the objective
"CPM" 300 of 300 (the engine offers modularity only).

## Interfaces called

- **leidenalg 0.12.0:** `find_partition`; `Optimiser()` with `set_rng_seed`, `move_nodes`,
  `merge_nodes_constrained`, and its attributes `consider_comms`, `refine_consider_comms` (read and
  set), `optimise_routine`, `refine_routine`, `refine_partition`, `consider_empty_community`,
  `max_comm_size`, `min_comm_size`, `community_constraint_enforcement` (read); the constants
  `ALL_COMMS`, `ALL_NEIGH_COMMS`, `RAND_COMM`, `RAND_NEIGH_COMM`, `MOVE_NODES`, `MERGE_NODES`;
  `RBConfigurationVertexPartition` and `CPMVertexPartition` (constructor arguments `graph`,
  `initial_membership`, `weights`, `node_sizes`, `resolution_parameter`) with `membership`,
  `aggregate_partition`, `from_coarse_partition`, `renumber_communities`, `diff_move`, `move_node`,
  `weight_to_comm`, `weight_from_comm`, `total_weight_to_comm`, `total_weight_from_comm`, `graph`;
  `__version__`, `version`; `help()` of `find_partition`, `Optimiser` and the three partition classes.
- **igraph 1.0.0 (python-igraph):** `Graph(n, edges, directed)`, `add_vertices`, `add_edges` and the
  `weight` edge attribute (through the callers' helpers), `vcount`, `ecount`, `is_directed`,
  `get_edgelist`, `es[...]`, `vs[...]`, `strength`, `Graph.Famous`, `Graph.community_leiden`
  (`objective_function`, `weights`, `resolution`, `beta`, `initial_membership`, `n_iterations`,
  `node_weights`) with the result's `membership` and `quality`, `set_random_number_generator`,
  `__version__`; `help()` of `community_leiden` and `set_random_number_generator`.
- **The callers:** `scanpy.tl.leiden`, `scanpy._utils.get_igraph_from_adjacency`,
  `scanpy._utils.random._RNGIgraph`; `snapatac2.tl.leiden`.

## What it was checked on

Same seed and same graph on both sides, the engine through the suite's library interface
(`msa_graph_compat_probe`), against label tables written by the packages. "Same labels" means every
label equal, cluster numbers included.

| graphs | seeds | `leidenalg` (scanpy default) | `igraph` as SnapATAC2 calls it | `igraph` as scanpy calls it |
|---|---|---|---|---|
| scanpy's own graphs of five reference runs (PBMC, 2,706 to 2,718 cells): RNA `connectivities` and the weighted-nearest-neighbour graph | 0 to 99 | 1,000 of 1,000 | | 1,000 of 1,000 |
| SnapATAC2's own neighbour matrices of the same runs: ATAC and joint (50 neighbours) | 0 to 99 | | 1,000 of 1,000 | |
| the ten neighbour graphs of the earlier study (R's exact-neighbour SNN graphs, 2,822 to 10,687 cells) with their SNN weights | 0 to 99 | 1,000 of 1,000 | | 1,000 of 1,000 |
| three of those graphs (6,596 and 10,687 cells) handed over as neighbour matrices | 0 to 19 | | 60 of 60 | |
| the same ten with every weight 1 | 0 to 19 | 200 of 200 | | |
| 64 constructed graphs of 2 to 500 vertices, weights in [0.05, 1) | 0 to 19 | 1,280 of 1,280 | | 1,280 of 1,280 |
| the same with every weight 1 | 0 to 19 | 1,280 of 1,280 | 1,280 of 1,280 | 1,280 of 1,280 |
| resolutions 0.3, 0.5, 2 and 4 on two graphs | 0 to 19 | 160 of 160 | 160 of 160 | 160 of 160 |
| other numbers of iterations on two graphs (1, 2, 5; 1, 2, 5; 1, 5, until stable) | 0 to 19 | 120 of 120 | 120 of 120 | 120 of 120 |
| graphs changed in one entry (12 changes of each of five graphs) | 0 to 4 | 120 of 120 | 120 of 120 | 60 of 60 |
| the clusters the five reference runs themselves wrote (the run's seed) | 1 to 5 | 10 of 10 files | 10 of 10 files | |

All runs counted here have the same labels; the figures are those of a fresh build of the final sources. The order
in which the entries of a row are stored does not change SnapATAC2's result (rows stored nearest first against
rows stored by column: 20 of 20 runs), so the engine reads the entries as a set. A 65th constructed graph has no edge: scanpy's helper
raises on a matrix without entries, and the engines return every vertex alone.

## What is known not to match, or is not covered

- **`leidenalg`: graphs with real-valued weights where two gains are equal as real numbers.** The
  engine evaluates a gain in the library's form (rule 8) from its own sums. With whole-number weights
  every sum is exact and the constructed graphs agree in all 2,560 runs. With real weights the
  library's sums over arcs can differ from the engine's in the last place, so exactly tied gains could
  be decided differently; none occurred in the runs above.
- **`leidenalg`: other calls.** Only `RBConfigurationVertexPartition` on a graph with arcs both ways
  (a symmetric matrix), no initial membership, no `max_comm_size`. A stored diagonal (self-edge) is
  refused. `directed=False`, other partition types and SnapATAC2's `use_leidenalg=True` (an undirected
  graph with parallel edges) were not checked.
- **`igraph`: other calls.** Only the objective "modularity", `beta` 0.01 (other values enter the
  same formula but were not run), no initial membership and no vertex weights given. The objective
  "CPM" agrees in the model but is not offered by the engine. `snap.tl.leiden(weighted=True)` (weights
  exp(-distance)) was not run. A stored diagonal entry is refused.
- **`igraph`: not separated by any run.** Whether a cluster whose gain is exactly zero enters the
  draw of the refinement (the engine lets it, as the package does); whether moves are also dropped
  when the first level ends with every vertex alone (the engine keeps them).
- **Other versions.** leidenalg 0.10.2 and leidenbase 0.1.35 refine by the largest gain
  (`--leiden-engine seurat5`); 0.12.0 with a neighbour drawn at random. Nothing says another version
  of either library follows these rules.
- **After the library.** The label `-1` of SnapATAC2 for clusters under 5 cells is an option of
  `leiden_igraph()` (`min_cluster_size`); the callers' string labels start at 0 as the suite's do.

## The libraries against themselves

Measured with the packages' own functions on their own graphs of the reference runs (10 seeds, all
45 pairs; `tables/self_behaviour.md` of the study's outputs has every row).

| call | graph | repeat | another seed: pairs with the same partition | ARI between seeds, min / median / max | cells that change cluster, min / median / max |
|---|---|---|---|---|---|
| `sc.tl.leiden()` (leidenalg 0.12.0) | RNA, 2,718 cells | identical (5 of 5) | 0 of 45 | 0.64 / 0.82 / 0.95 | 70 / 273 / 688 |
| `sc.tl.leiden()` (leidenalg 0.12.0) | weighted nearest neighbours, 2,711 cells | identical | 0 of 45 | 0.71 / 0.84 / 0.94 | 109 / 370 / 608 |
| `sc.tl.leiden(flavor="igraph", n_iterations=2)` | RNA, 2,718 cells | identical | 0 of 45 | 0.62 / 0.82 / 0.95 | 68 / 266 / 694 |
| `snap.tl.leiden()` (igraph 1.0.0) | ATAC, 2,718 cells | identical | 4 of 45 | 0.91 / 0.996 / 1.00 | 0 / 8 / 219 |
| `snap.tl.leiden()` (igraph 1.0.0) | joint, 2,712 cells | identical | 7 of 45 | 0.97 / 0.996 / 1.00 | 0 / 5 / 37 |

- **Threads and BLAS kernel:** four threads on four CPUs, and `OPENBLAS_CORETYPE` Haswell or
  Sandybridge, give the single-thread labels (10 of 10 seeds for each call and setting). Nothing in
  the three calls runs in parallel or calls BLAS.
- **A graph that differs in one entry, same seed** (four changes of each kind per graph, five seeds;
  cells that change cluster under the best matching of clusters):

| call | one stored pair or entry removed | one added | one weight raised by one unit in the last place |
|---|---|---|---|
| `sc.tl.leiden()` (two graphs) | another partition in 21 of 40; ARI down to 0.84, up to 311 cells | same partition in 40 of 40 | same in 40 of 40 |
| `sc.tl.leiden(flavor="igraph")` (one graph) | another in 3 of 20; ARI down to 0.87, up to 367 cells | another in 1 of 20; ARI 0.91, 147 cells | same in 20 of 20 |
| `snap.tl.leiden()` (two graphs; no weights are read) | another in 3 of 40; ARI down to 0.92, up to 209 cells | another in 1 of 40; ARI 0.98, 32 cells | same in 40 of 40 |

  On every changed graph the engine again returned the library's labels (the row of the table above).

## In the run stage

Added after the record above: the two engines are values of `run --leiden-engine` (`leidenalg`,
`igraph`), with `--leiden-iterations`, `--leiden-generator`, `--leiden-numbering` and
`--leiden-min-cluster-size`, and `--cluster-compat scanpy` sets `leidenalg` (`src/pipeline.cpp`;
the Leiden section of `METHODS.md` says what is handed over and what the options stand for). For
that, the callers were read again in the installed versions for the arguments of their calls only
(`scanpy/tools/_leiden.py` and `scanpy/_utils` of scanpy 1.11.5, BSD-3-Clause;
`snapatac2/tools/_clustering.py` and `snapatac2/_utils.py` of SnapATAC2 2.8.0, MIT). leidenalg and
igraph were run through `sc.tl.leiden` and `snap.tl.leiden` only, to write the labels the run stage
is compared with; nothing of theirs was read.

Through the run stage, same seed on both sides, every label equal to the package's (leidenalg
0.12.0 and igraph 1.0.0 through scanpy 1.11.5): PBMC 3k with `scale`, five reference runs, the
default call 5 of 5 and the tutorial's call 5 of 5; CAT-ATAC RNA with `scale` (12,223 cells, the
approximate search), two seeds, both calls 4 of 4; a constructed input, 18 calls and seeds (ctest
`scanpy_leiden_run`, SnapATAC2's call on a symmetric matrix among them). In every run of the task,
with and without `scale` (28 runs on PBMC and CAT-ATAC), the run's labels are those scanpy's call
returns on the run's own graph for the seed. Without `scale` the run's graph is not scanpy's and
the labels of a seed are scanpy's in 3 of 5 PBMC runs for the default call and 2 of 5 for the
tutorial's (`METHODS.md`, "Through the run stage").
