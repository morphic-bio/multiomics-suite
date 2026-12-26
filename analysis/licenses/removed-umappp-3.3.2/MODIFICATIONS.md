# Local changes to umappp

Upstream: https://github.com/libscran/umappp, tag v3.3.2, commit fbbb6db (BSD-2-Clause).
The diff against upstream is `umappp_local.patch` in this directory.

## Change 1: a waiting thread gives up its CPU after a bounded number of checks

File: `include/umappp/optimize_layout.hpp` (`BusyWaiterThread`, used by
`optimize_layout_parallel`).

### What upstream does

The parallel layout optimization starts `num_threads_optimize - 1` worker threads. The calling
thread prepares one observation per thread, hands them out, and waits for all of them before it
prepares the next group. Both sides wait in an empty loop on an atomic flag: a worker for its
next observation, the calling thread for each worker. No thread sleeps or yields, so the
optimization keeps as many CPUs busy as it has threads for as long as it runs.

### What goes wrong

A group of observations is a few microseconds of work. If one of the threads that holds work is
not on a CPU, the group cannot end, and the threads that are on a CPU keep theirs although they
are only waiting. The thread with work runs again when the scheduler removes a waiting thread
at the end of its time slice (3 ms on the Linux 6.8 machine used here). Each group then costs
milliseconds. This happens whenever the optimization has fewer CPUs than threads:

- the process is limited to fewer CPUs than its thread count (CPU affinity, a container CPU set);
- another busy process or thread runs on one of its CPUs, even a single-threaded one.

The optimization still ends, with the layout a single thread gives, but the step takes up to
several hundred times as long, and uses every CPU it has left for the whole time.

Measured with the analysis `run` stage on a 10x Multiome PBMC data set (2,857 cells, 500 epochs),
one run per cell, seconds for the RNA UMAP step:

| Threads | CPUs given | Other load on those CPUs | Upstream | With the change |
|---|---|---|---|---|
| 8 | 8 | none | 1.80 | 1.85 |
| 12 | 12 | none | 1.78 | 1.84 |
| 12 | 7 | none | about 530, projected: 17, 41, 59 and 75 of 500 epochs after 20, 40, 60 and 80 s | 2.40 |
| 8 | 8 | one busy single-threaded process on one of them from the start of the run | 163 | 2.12 |
| 8 | 8 | the same process, free to move over the eight | 167 | not run |
| 8 | 8 | the same process, on one of them, arriving as the step starts | 8.3 | not run |

In the 163 s and 167 s runs the eight threads had exactly seven CPUs between them for the whole
step (CPU time 7.00 times the wall time): the scheduler left the other process alone on its CPU.
In the 8.3 s run they had 7.16: for part of the time one thread shared the eighth CPU with the
other process. Which of the two the scheduler does was not controlled. A further upstream run
with the other process present during all three UMAP steps took 9.7, 9.1 and 11.2 s for the
RNA, ATAC and joint steps (1.8, 1.7 and 2.1 s undisturbed), with 7.14 to 7.16 CPUs. With 12
threads on 7 CPUs the step stalled in each of three runs (seeds 0 and 1).

### The change

`busy_wait_step`: a waiting thread checks its flag 4,096 times as before, and from then on calls
`std::this_thread::yield()` at every further check. Both waiting loops use it. A thread that has
work and no CPU then gets one after microseconds.

Nothing else changes. The calling thread still draws all random numbers and decides the groups,
and still waits for every worker of a group, so the order of the arithmetic does not depend on
when a thread runs. The layout is the same, bit for bit, as with the upstream headers and as with
one thread. Checked: the unit test below; the RNA, ATAC and joint layouts of the PBMC runs of the
table, with 8 threads (seed 0, with and without the doublet step) and 12 threads (seeds 0 and 1);
and the stand-alone program below, which gave one layout in every run.

### The limit of 4,096 checks

A stand-alone program with the analysis layer's options (3,000 points in eight groups, 15
neighbours), seconds for the optimization.

Every thread with its own CPU, 500 epochs, three runs each (one thread: 2.93):

| Checks before yielding | 8 threads, 8 CPUs | 12 threads, 12 CPUs |
|---|---|---|
| no limit (upstream) | 1.82, 1.84, 1.82 | 1.83, 1.83, 1.82 |
| 256 | 1.90, 1.90, 1.92 | 1.90, 1.86, 1.86 |
| 4,096 | 1.84, 1.84, 1.84 | 1.84, 1.81, 1.84 |
| 16,384 | 1.83, 1.78, 1.78 | 1.80, 1.80, 1.82 |

Fewer CPUs than threads, 200 epochs (three threads on three CPUs: 0.85 to 0.88 for upstream and
for limits of 4,096 and more, 0.88 and 0.90 for 256):

| Checks before yielding | 3 threads, 2 CPUs | 6 threads, 3 CPUs |
|---|---|---|
| no limit (upstream) | stopped after 25 | stopped after 25 |
| 256 | 1.4 | 1.1 |
| 4,096 | 2.3 | 1.4 |
| 16,384 | 4.7 | 2.9 |
| 131,072 | stopped after 25 | 12.3 |

With 4,096 checks the step is not measurably slower when every thread has a CPU (256 checks cost
2 to 5%), and takes 1.3 to 2.6 times as long, not hundreds of times, when CPUs are short.

### Test

`umap_finishes_with_fewer_cpus_than_threads` in `analysis/tests/unit/test_algorithms.cpp`: eight
threads limited to two CPUs must give the one-thread layout in a time of the same order as one
thread. With the upstream header the test takes 19 s and fails on the time; with the change it
takes 0.05 s.

## Not changed

- The threads still use their CPUs while they wait (first the empty loop, then `yield`), so the
  CPU time of the step is about the wall time multiplied by the number of threads, as upstream.
- No result depended on this: only the time did.
