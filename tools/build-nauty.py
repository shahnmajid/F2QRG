#!/usr/bin/env python3
"""Build the supplied nauty 2.8.9 source for this 64-bit macOS/Linux system."""
import os,platform,shlex,shutil,subprocess,sys,tarfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
if sys.platform not in ('darwin','linux'):raise SystemExit('Use macOS or Linux (or WSL).')
work=root/'nauty/build';work.mkdir(exist_ok=True)
with tarfile.open(root/'nauty/source.tar.gz') as archive:
    archive.extractall(work,filter='data')
source=work/'nauty-2.8.9'
env=os.environ.copy();env['CFLAGS']='-O3 -fPIC'
subprocess.run(['sh','./configure'],cwd=source,env=env,check=True)
subprocess.run(['make','clean'],cwd=source,check=True)
subprocess.run(['make','geng','labelg','nautyL1.a'],cwd=source,env=env,check=True)
cc=shlex.split(env.get('CC','cc'))
if sys.platform=='darwin':
    name='libnautyL1-2.8.9.dylib'
    link=['-dynamiclib','-Wl,-all_load','nautyL1.a','-lm','-o',str(root/name)]
else:
    name='libnautyL1-2.8.9.so'
    link=['-shared','-Wl,--whole-archive','nautyL1.a','-Wl,--no-whole-archive','-lm','-o',str(root/name)]
subprocess.run(cc+link,cwd=source,check=True)
for name in ('geng','labelg'):shutil.copy2(source/name,root/'nauty'/name)
print('Built geng, labelg and the matching 64-bit library. Run tests/verify.py next.')
