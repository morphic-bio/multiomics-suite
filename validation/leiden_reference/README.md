# Second Leiden engine: partitions of the Java program

Files for the unit tests of `--leiden-engine reference` (`analysis/tests/unit/test_leiden_reference.cpp`),
which check the translated Leiden algorithm of the networkanalysis package against the Java program
itself.

- `ReferenceLeiden.java` runs the Leiden algorithm of the release jar (`nl.cwts:networkanalysis:1.3.0`,
  MIT) through its public classes on an edge list, with the objective the engine uses: vertex weight
  = weight of the vertex's edges (plus 1 with self-edges), resolution divided by the total vertex
  weight, randomness 0.01, `java.util.Random` with the seed. With `trace` it writes the cluster of
  every vertex after each iteration.
- `JavaRandomValues.java` prints values of `java.util.Random`.
- `make_fixtures.py JAR WORK_DIR OUT.hpp` compiles both, builds seven small graphs (two with edge
  weights that are sums of powers of two), runs the program for seeds 1 to 3 with and without
  self-edges, and writes `analysis/tests/unit/leiden_reference_fixtures.hpp`.

The fixtures in the repository were written with OpenJDK 17.0.20 and the jar from Maven Central
(SHA-256 9b3fd0fed2f39793def9516ac036e5cce39d46a704df5d902ccd762ca90a45c5), whose Java sources are
those of tag 1.3.0 of https://github.com/CWTSLeiden/networkanalysis.

Beyond the fixtures, the same driver and the translation with `java.util.Random` returned the same
cluster for every vertex after each of ten iterations on 65 small graphs with unit weights (20
seeds), on 126 small graphs with weights (10 seeds), each with and without self-edges, and on ten
neighbour graphs of 2,822 to 10,687 cells with self-edges (100 seeds; after every iteration for 3
seeds).
