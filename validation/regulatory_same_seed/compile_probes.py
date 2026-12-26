"""Compile validation probes serially using an existing analysis CMake build."""
import argparse
import json
from pathlib import Path
import shlex
import subprocess

p=argparse.ArgumentParser();p.add_argument('build',type=Path);p.add_argument('output',type=Path)
p.add_argument('probes',nargs='*');a=p.parse_args()
a.build=a.build.resolve();a.output=a.output.resolve();a.output.mkdir(parents=True,exist_ok=True)
target=a.build/'CMakeFiles/msa_unit_tests.dir'
flags={}
for line in (target/'flags.make').read_text().splitlines():
    if ' = ' in line:
        key,value=line.split(' = ',1);flags[key]=shlex.split(value)
link=shlex.split((target/'link.txt').read_text())
compiler=link[0];linkflags=[];i=1
while i<len(link):
    token=link[i]
    if token=='-o':i+=2;continue
    if token.endswith('.o'):i+=1;continue
    linkflags.append(token);i+=1
root=Path(__file__).resolve().parent
sources=[root/(name if name.endswith('.cpp') else name+'.cpp') for name in a.probes] if a.probes else sorted(root.glob('*_probe.cpp'))
commands=[]
for source in sources:
    obj=a.output/(source.stem+'.o');binary=a.output/source.stem
    compile=[compiler,*flags.get('CXX_DEFINES',[]),*flags.get('CXX_INCLUDES',[]),*flags.get('CXX_FLAGS',[]),'-c',str(source),'-o',str(obj)]
    command=[compiler,str(obj),*linkflags,'-o',str(binary)]
    for cmd in [compile,command]:
        commands.append(cmd);subprocess.run(cmd,cwd=a.build,check=True)
(a.output/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
