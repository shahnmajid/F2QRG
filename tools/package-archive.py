#!/usr/bin/env python3
"""Validate complete v3 JSONL graph blocks and write a reproducible gzip archive."""
import argparse,collections,gzip,hashlib,json,os
from pathlib import Path

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('input',type=Path);p.add_argument('output',type=Path)
 p.add_argument('--manifest',type=Path,required=True)
 a=p.parse_args()
 if a.output.resolve()==a.input.resolve():p.error('output must differ from input')
 a.output.parent.mkdir(parents=True,exist_ok=True)
 temporary=Path(str(a.output)+'.tmp');digest=hashlib.sha256();bytes_read=0
 rows={};active=None;seen=set();meta=0;lines=0
 try:
  with a.input.open('rb') as source, temporary.open('wb') as target:
   with gzip.GzipFile(filename='',fileobj=target,mode='wb',compresslevel=6,mtime=0) as archive:
    for lines,line in enumerate(source,1):
     if not line.endswith(b'\n'):raise ValueError(f'incomplete physical line {lines}')
     r=json.loads(line);kind=r['type']
     if kind=='meta':
      if lines!=1 or r['program_version']!=3:raise ValueError('expected one version-3 meta record first')
      meta+=1
     elif kind=='graph_start':
      if active is not None:raise ValueError('new graph before completion')
      if r['graph6'] in seen:raise ValueError('duplicate graph block')
      active=r;seen.add(r['graph6']);counts=collections.Counter()
     elif kind=='solution':
      if active is None or r['graph6']!=active['graph6']:raise ValueError('solution outside its graph block')
      if len(r['values'])!=len(active['variable_names']):raise ValueError('wrong solution coordinate count')
      counts['QLCs']+=1
      counts['star_QLCs']+=int(r['connection_star_preserving'])
      counts['flat_QLCs']+=int(r['flat'])
      counts['flat_star_QLCs']+=int(r['flat'] and r['connection_star_preserving'])
      counts['inner_QLCs']+=int(r['alpha_zero'])
     elif kind=='graph_complete':
      if active is None or r['graph6']!=active['graph6']:raise ValueError('completion outside its graph block')
      if r['truncated'] or r['N_total']!=counts['QLCs']:raise ValueError('truncated graph or inconsistent solution count')
      n=active['n'];row=rows.setdefault(n,collections.Counter());row['graphs']+=1
      for key,value in counts.items():row[key]+=value
      active=None
      if len(seen)%50000==0:print(f'{len(seen)} complete graph blocks checked',flush=True)
     else:raise ValueError(f'unknown record type {kind}')
     digest.update(line);bytes_read+=len(line);archive.write(line)
  if active is not None or meta!=1:raise ValueError('archive does not end at a completed graph')
  os.replace(temporary,a.output)
  compressed=hashlib.sha256()
  with a.output.open('rb') as f:
   for chunk in iter(lambda:f.read(1024*1024),b''):compressed.update(chunk)
  result=dict(input=a.input.name,compressed=a.output.name,complete=True,format_version=3,
      bytes=bytes_read,sha256=digest.hexdigest(),compressed_bytes=a.output.stat().st_size,
      compressed_sha256=compressed.hexdigest(),lines=lines,
      validation='JSON structure, unique complete graph blocks, coordinate lengths, truncation flags and per-graph solution counts; tensor equations not re-solved.',
      rows=[dict(n=n,**row) for n,row in sorted(rows.items())])
  a.manifest.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
 except BaseException:
  temporary.unlink(missing_ok=True);raise
if __name__=='__main__':main()
