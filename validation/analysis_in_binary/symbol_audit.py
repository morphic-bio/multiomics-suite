#!/usr/bin/env python3
"""Symbols defined both by the processing archives and by the analysis archives linked into
`multiomics` (0.10.0). Strong duplicates would be link errors or silent first-wins picks;
weak (inline/template) duplicates are merged by the linker, so each shared weak symbol is
listed with its demangled name and the archives defining it.

usage: symbol_audit.py BUILD_DIR REPORT.json   (BUILD_DIR: the builder's output, e.g. build/)
"""
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

build, report_path = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
receipt = json.loads((build / 'receipt.json').read_text())
archives = [Path(p) for p in receipt['archives']]
integration = build / 'native/libmultiomics_integration.a'
processing_names = ('libstar_suite.a', 'libchromap.a', 'librapidmacs.a', 'libhts.a', 'libmultiomics_integration.a')
groups = {'processing': [p for p in archives if p.name in processing_names] + [integration],
          'analysis': [p for p in archives if p.name not in processing_names]}
DEFINED = set('TtWVDdBbRrui')


def symbols(archive):
    out = subprocess.run(['nm', '--defined-only', '-P', str(archive)], capture_output=True, text=True).stdout
    found = {}
    for line in out.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[1] in DEFINED and parts[1].isupper() or (len(parts) >= 2 and parts[1] in 'uiVW'):
            found.setdefault(parts[0], set()).add(parts[1])
    return found


defs = {name: defaultdict(set) for name in groups}
kinds = {name: defaultdict(set) for name in groups}
for group, paths in groups.items():
    for archive in paths:
        for symbol, types in symbols(archive).items():
            defs[group][symbol].add(archive.name)
            kinds[group][symbol] |= types
shared = sorted(set(defs['processing']) & set(defs['analysis']))
demangled = dict(zip(shared, subprocess.run(['c++filt'], input='\n'.join(shared), capture_output=True,
                                            text=True).stdout.splitlines())) if shared else {}
BENIGN = ('std::', '__gnu_cxx::', 'typeinfo for std::', 'typeinfo name for std::', 'vtable for std::',
          'operator new', 'operator delete', 'VTT for std::', 'guard variable for std::')
rows = []
for symbol in shared:
    name = demangled.get(symbol, symbol)
    strong = {k for k in kinds['processing'][symbol] | kinds['analysis'][symbol] if k in 'TDBR'}
    rows.append({'symbol': symbol, 'demangled': name, 'strong_types': sorted(strong),
                 'types': sorted(kinds['processing'][symbol] | kinds['analysis'][symbol]),
                 'processing': sorted(defs['processing'][symbol]), 'analysis': sorted(defs['analysis'][symbol]),
                 'standard_library': name.startswith(BENIGN) or name.lstrip('_').startswith('ZNSt')})
other = [r for r in rows if not r['standard_library']]
strong = [r for r in rows if r['strong_types']]
report = {'archives': {g: [str(p) for p in paths] for g, paths in groups.items()},
          'shared_symbols': len(rows), 'shared_standard_library': len(rows) - len(other),
          'shared_other': len(other), 'shared_with_strong_definition': len(strong),
          'other': other, 'strong': strong}
report_path.write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps({k: report[k] for k in ('shared_symbols', 'shared_standard_library', 'shared_other',
                                         'shared_with_strong_definition')}))
namespaces = defaultdict(int)
for r in other:
    namespaces[r['demangled'].split('(')[0].split('<')[0].rsplit('::', 1)[0][:60]] += 1
for ns, n in sorted(namespaces.items(), key=lambda x: -x[1])[:40]:
    print(n, ns)
