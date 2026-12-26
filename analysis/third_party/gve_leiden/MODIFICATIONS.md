# Historical GVE algorithm identifier

The vendored implementation is removed. This notice-only path is retained
because existing run provenance names it in the `gve_leiden` algorithm ID.
There are no implementation headers or compiled include dependencies here.

The attributed static kernels now live in `analysis/src/gve_kernels.hpp`,
with suite-owned CSR storage/support in `analysis/src/gve_storage.hpp`.
Original [modification history](../../licenses/removed-gve-leiden-f741a40/MODIFICATIONS.md),
[local patch](../../licenses/removed-gve-leiden-f741a40/gve_leiden_local.patch),
[source inventory](../../licenses/removed-gve-leiden-f741a40/VENDORED.txt)
and MIT licence are retained. The existing community-zero fix and numerical
operation order are unchanged; completion checks are reported separately.
