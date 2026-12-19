#!/usr/bin/env python3
"""Refresh file checksums and build the code ZIP, excluding the raw release asset."""
from pathlib import Path
import fnmatch,hashlib,json,zipfile
ROOT=Path(__file__).resolve().parents[1]

def included(p):
    r=p.relative_to(ROOT)
    if any(part in {'__pycache__','.venv','.git'} for part in r.parts): return False
    if r.parts[:2]==('finite-fields','results'): return False
    if r.parts[:2] in [('tests','work'),('nauty','build')]: return False
    if r.parts[0]=='release-assets' and p.suffix=='.gz': return False
    if p.name=='MANIFEST.json': return False
    patterns=['.DS_Store','*.pyc','*.aux','*.log','*.out','*.toc','*.synctex.gz','*.sqlite*','*.lock','*.tmp','*.interrupted-*.jsonl']
    if any(fnmatch.fnmatch(p.name,k) for k in patterns): return False
    return not (len(r.parts)==1 and fnmatch.fnmatch(p.name,'qlc_raw*.jsonl'))

def main():
    files=sorted(p for p in ROOT.rglob('*') if p.is_file() and included(p))
    records=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files]
    manifest=ROOT/'MANIFEST.json'
    manifest.write_text(json.dumps(dict(version='2026.12.19',description='Code ZIP contents; large archive supplied separately.',files=records),indent=2)+'\n')
    output=ROOT.parent/'qlc-github-code.zip'
    temporary=output.with_suffix('.zip.tmp')
    with zipfile.ZipFile(temporary,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(files+[manifest]): z.write(p,str(p.relative_to(ROOT.parent)))
    with zipfile.ZipFile(temporary) as z:
        assert z.testzip() is None
        for r in records:
            assert hashlib.sha256(z.read(ROOT.name+'/'+r['path'])).hexdigest()==r['sha256']
    temporary.replace(output)
    print(json.dumps(dict(zip=str(output),files=len(files)+1,bytes=output.stat().st_size,sha256=hashlib.sha256(output.read_bytes()).hexdigest())))

if __name__=='__main__':main()
