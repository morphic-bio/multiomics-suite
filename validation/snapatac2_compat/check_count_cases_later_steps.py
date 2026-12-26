"""The option sets of the count driver's SnapATAC2 experiment (native/run/tests/mrun_tests.cpp) through the run stage's
own validation, which the driver calls: the experiment as given is accepted, and each replaced value is refused with
the text the driver's test expects. The composed executable is not built here; this reads the test file itself.
It reads a quoted value with a comma, and count's own key atac_markers (--atac-markers).
usage: check_count_cases_later_steps.py ANALYZE_EXE MRUN_TESTS_CPP"""
import csv
import io
import re
import subprocess
import sys
from pathlib import Path

exe, source = sys.argv[1], Path(sys.argv[2]).read_text()
block = source[source.index('make_fixture(base / "snapatac2_values"'):]
block = block[:block.index("\n  bad(\"regulatory.link-pvalue\"")]
text = "".join(re.findall(r'"((?:[^"\\]|\\.)*)"', block[:block.index("const auto snap_experiment")])[2:])
text = text.replace("\\n", "\n").replace('\\"', '"')
options = []
for row in csv.reader(io.StringIO(text)):
    if len(row) == 2 and row[0].startswith("run."):
        options.append((row[0][4:], row[1]))
    elif len(row) == 2 and row[0] == "atac_markers":
        options.append(("atac-markers", row[1]))


def refused(opts):
    args = [exe, "run", "--out-dir", "unused", "--input-h5mu", "unused.h5mu"]
    for k, v in opts:
        args += ["--" + k, v]
    p = subprocess.run(args, capture_output=True, text=True)
    # a set that passes the validation stops later, at the input that does not exist
    return p.stderr.strip()


message = refused(options)
assert "unused.h5mu" in message or "cannot" in message.lower() or "open" in message.lower(), message
print(f"{len(options)} forwarded pairs accepted by the validation (the run then stops at the missing input: {message[:60]!r})")
bad = re.findall(r'bad_snap\("(run\.[^"]+|atac_markers)", "([^"]*)", "([^"]*)"\)', block)
failures = 0
for key, value, expected in bad:
    key = "atac-markers" if key == "atac_markers" else key[4:]
    message = refused([(k, v) for k, v in options if k != key] + [(key, value)])
    ok = expected in message
    failures += not ok
    print(("ok   " if ok else "FAIL ") + f"{key}={value}: expects {expected!r}; message: {message[:150]}")
print(f"{len(bad)} rejected values, {failures} with another message")
# the regulatory stage as count renders it, with the SnapATAC2 enrichment value forwarded: refused
p = subprocess.run([exe, "regulatory", "--input", "unused/analysis.h5mu", "--out-dir", "unused_out", "--fasta", "unused.fa", "--group-column",
                    "wnn_leiden", "--threads", "2", "--enrichment-compat", "snapatac2"], capture_output=True, text=True)
ok = p.returncode != 0 and "no analysis object" in p.stderr
print(("ok   " if ok else "FAIL ") + "regulatory.enrichment-compat=snapatac2 under count's regulatory command: " + p.stderr.strip()[:160])
sys.exit(1 if failures or not ok else 0)
