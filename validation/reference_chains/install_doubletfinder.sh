#!/usr/bin/env bash
# Install the pinned reference-only R supplement in a new external directory.
# Usage: install_doubletfinder.sh OUTPUT CPU_LIST
set -euo pipefail
OUT=$(realpath -m "$1")
CPUS=$2
test ! -e "$OUT"
mkdir -p "$OUT/library" "$OUT/sources"
curl -fL https://codeload.github.com/chris-mcginnis-ucsf/DoubletFinder/tar.gz/1b244d8f0d54b4b1cb4365639931bbb16f01e1cd -o "$OUT/sources/DoubletFinder.tar.gz"
curl -fL https://cloud.r-project.org/src/contrib/fields_17.3.tar.gz -o "$OUT/sources/fields_17.3.tar.gz" ||
  curl -fL https://cloud.r-project.org/src/contrib/Archive/fields/fields_17.3.tar.gz -o "$OUT/sources/fields_17.3.tar.gz"
python3 - "$OUT" <<'PY'
import hashlib,pathlib,sys,tarfile
p=pathlib.Path(sys.argv[1])/'sources'
for name,sha in [('DoubletFinder.tar.gz','64a46212e8e1b45d754694b0f08ddc2b5ffba623695527da66ab479cd344de82'),
                 ('fields_17.3.tar.gz','1d3a9cd6e119ecbfe422ba788dca3b62bfb890d1af945f6bfff3cf2fcc29d9b3')]:
    assert hashlib.sha256((p/name).read_bytes()).hexdigest()==sha
with tarfile.open(p/'DoubletFinder.tar.gz') as t:
    member=next(m for m in t.getmembers() if m.name.endswith('/DESCRIPTION'))
    text=t.extractfile(member).read().decode()
    assert '\nLicense: CC0\n' in text
    (p/'DoubletFinder-DESCRIPTION').write_text(text)
PY
docker run --rm --network none --cpuset-cpus "$CPUS" \
  -e OPENBLAS_CORETYPE=Haswell -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 -e MAKEFLAGS=-j1 \
  -v "$OUT:/out" --entrypoint Rscript \
  sha256:4b3eed2736194576a7f0001f5cc50498bb42185afbbc6ff5947b7f65c771df8a \
  -e '.libPaths(c("/out/library",.libPaths()));
      install.packages(c("/out/sources/fields_17.3.tar.gz","/out/sources/DoubletFinder.tar.gz"),
        repos=NULL,type="source",lib="/out/library");
      stopifnot(packageDescription("DoubletFinder")$License=="CC0",
        as.character(packageVersion("DoubletFinder"))=="2.0.6");
      p<-installed.packages();write.table(p[,c("Package","Version","License","LibPath")],
        "/out/installed.tsv",sep="\t",row.names=FALSE,quote=FALSE);
      writeLines(capture.output(packageDescription("DoubletFinder")),"/out/DoubletFinder-description.txt")' \
  > "$OUT/install.log" 2>&1
