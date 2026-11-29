#!/usr/bin/env python3
"""Split the paper atlas without changing the browser, routes or counts.
Writes standalone SVG/TikZ assets; --embed refreshes marked manuscript figures.
"""
from pathlib import Path
from collections import Counter
from copy import deepcopy
import argparse,json,math,re,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parent
NS='{http://www.w3.org/2000/svg}'
ET.register_namespace('',NS[1:-1])
ALIAS={'C01':r'K_2','C02':r'K_3','C03':r'C_4','C04':r'C_4','C05':r'K_4','C06':r'C_5','C08':r'K_2\vee3K_1','C09':r'K_5','C10':r'C_6','C12':r'K_{2,4}','C13':r'K_{2,4}','C18':r'K_2\vee2K_2','C19':r'K_{2,2,2}','C20':r'K_{2,2,2}','C21':r'K_6'}
SVG_ALIAS={'C01':'K₂','C02':'K₃','C03':'C₄','C04':'C₄','C05':'K₄','C06':'C₅','C08':'K₂ ∨ 3K₁','C09':'K₅','C10':'C₆','C12':'K₂,₄','C13':'K₂,₄','C18':'K₂ ∨ 2K₂','C19':'K₂,₂,₂','C20':'K₂,₂,₂','C21':'K₆'}

# Translate whole components, including their loops and arrow labels.
# The four-node butterfly retains extra space before K_2 vee 3K_1.
SHIFTS={
 'C04':(140,-30),'C06':(50,-30),'C07':(-80,-30),'C08':(30,-30),
 'C09':(140,-30),'C11':(50,-30),'C13':(-40,-30),'C14':(-130,-30),
 'C15':(140,-30),'C16':(50,-30),'C17':(-40,-30),'C19':(-130,-30),
}
CYCLES={'C03','C04','C06','C10'}

def prepare_source(source,q):
 source=deepcopy(source);group=source.find(NS+'g')
 node_cluster={n['id']:n['cluster'] for n in q['nodes']}
 sections={};current=None
 for e in list(group):
  if e.tag==NS+'text' and e.get('data-cluster'):
   current=e.get('data-cluster');sections[current]=[]
  if current:sections[current].append(e)
 # The vertices are already on a regular polygon; join cyclic neighbours.
 for cid in CYCLES:
  items=sections[cid];lines=[e for e in items if e.tag==NS+'line']
  dots=[e for e in items if e.tag==NS+'circle']
  assert len(lines)==len(dots)
  for i,line in enumerate(lines):
   a,b=dots[i],dots[(i+1)%len(dots)]
   for key,value in [('x1',a.get('cx')),('y1',a.get('cy')),('x2',b.get('cx')),('y2',b.get('cy'))]:line.set(key,value)
 def translate(e,dx,dy):
  for item in e.iter():
   for key in ['x','x1','x2','cx']:
    if key in item.attrib:item.set(key,str(float(item.get(key))+dx))
   for key in ['y','y1','y2','cy']:
    if key in item.attrib:item.set(key,str(float(item.get(key))+dy))
   if item.tag==NS+'path':
    tokens=re.findall(r'[MLC]|-?\d+(?:\.\d+)?',item.get('d'));axis=0
    for i,t in enumerate(tokens):
     if t in 'MLC':axis=0
     else:tokens[i]=str(float(t)+(dx if axis%2==0 else dy));axis+=1
    item.set('d',' '.join(tokens))
 current=None
 for e in group:
  if e.tag==NS+'text' and e.get('data-cluster'):current=e.get('data-cluster')
  cid=current
  if 'bundle' in e.get('class',''):
   a,b=e.get('data-source'),e.get('data-target');cid=node_cluster[a]
   if cid in SHIFTS:assert node_cluster[b]==cid
  elif e.get('class')=='qrg-node':cid=node_cluster[e.get('data-node')]
  if cid in SHIFTS:translate(e,*SHIFTS[cid])
 # Give the two isomorphic connections room for separate arrows and counts.
 for e in group:
  if e.get('data-node')=='Q12' or (e.get('data-source')=='Q12' and e.get('data-target')=='Q12'):
   translate(e,90,0)
 # Open each self-loop to a sixty-degree arc on its node. Preserve the
 # outward reach and orientation; widen its shoulders with the contacts.
 node_elements={e.get('data-node'):e for e in group if e.get('class')=='qrg-node'}
 for e in group:
  a,b=e.get('data-source'),e.get('data-target')
  if not a or a!=b:continue
  circle=node_elements[a].find(NS+'circle');cx=float(circle.get('cx'));cy=float(circle.get('cy'))
  path=e.find(NS+'path');v=list(map(float,re.findall(r'-?\d+(?:\.\d+)?',path.get('d'))))
  assert len(v)==8
  ux=(v[0]+v[6])/2-cx;uy=(v[1]+v[7])/2-cy
  norm=math.hypot(ux,uy);ux/=norm;uy/=norm
  tx,ty=-uy,ux
  sign=1 if (v[0]-v[6])*tx+(v[1]-v[7])*ty>0 else -1
  radius=float(circle.get('r'))+1
  spread=radius*math.sin(math.pi/6);reach=radius*math.cos(math.pi/6)
  old_spread=((v[0]-v[6])*tx+(v[1]-v[7])*ty)*sign/2
  for offset,side in [(0,sign),(6,-sign)]:
   v[offset]=cx+reach*ux+side*spread*tx;v[offset+1]=cy+reach*uy+side*spread*ty
  for offset,side in [(2,sign),(4,-sign)]:
   v[offset]+=side*(spread-old_spread)*tx;v[offset+1]+=side*(spread-old_spread)*ty
  path.set('d',f'M {v[0]:.3f} {v[1]:.3f} C '+ ' '.join(f'{x:.3f}' for x in v[2:]))
 for e in group:
  if 'bundle' not in e.get('class',''):continue
  a,b=e.get('data-source'),e.get('data-target')
  path,label=e.find(NS+'path'),e.find(NS+'text')
  if (a,b)==('Q11','Q12'):
   path.set('d','M1221 1500 C1258 1513 1317 1513 1354 1500')
   label.set('x','1287.5');label.set('y','1536')
  elif (a,b)==('Q12','Q11'):
   path.set('d','M1354 1480 C1317 1467 1258 1467 1221 1480')
   label.set('x','1287.5');label.set('y','1448')
  elif a==b and node_cluster[a] in {n['cluster'] for n in q['nodes'] if n['q']==0} and len(label.text)==1:
   # Keep the existing side of the loop, with a small clear gap to the glyph.
   v=list(map(float,re.findall(r'-?\d+(?:\.\d+)?',path.get('d'))))
   assert len(v)==8
   x=(v[0]+3*v[2]+3*v[4]+v[6])/8
   y=(v[1]+3*v[3]+3*v[5]+v[7])/8
   dx=float(label.get('x'))-x;dy=float(label.get('y'))-2-y
   length=(dx*dx+dy*dy)**.5
   label.set('x',str(x+25*dx/length));label.set('y',str(y+25*dy/length+2))
 # Centre each icon/name pair over its nodes; the lower co-Eulerian
 # components have their identifying headers below, away from incoming maps.
 node_elements={e.get('data-node'):e for e in group if e.get('class')=='qrg-node'}
 name_widths={'C08':150,'C18':150,'C12':85,'C13':85,'C19':110,'C20':110}
 for c in q['clusters']:
  cid=c['id'];items=sections[cid]
  circles=[node_elements[n].find(NS+'circle') for n in c['nodes']]
  xs=[float(e.get('cx')) for e in circles];ys=[float(e.get('cy')) for e in circles]
  centre=(min(xs)+max(xs))/2
  y=min(ys)-110
  if cid in {'C12','C20','C21'}:y=max(ys)+130
  if cid=='C18':y=min(ys)-130
  if cid=='C21':y=max(ys)+100
  if cid in {'C09','C11','C13','C14','C15','C16','C17','C19'}:y=min(ys)-90
  name_width=name_widths.get(cid,50) if cid in ALIAS else 0
  icon_x=centre-(18+name_width)/2 if name_width else centre
  dots=[e for e in items if e.tag==NS+'circle']
  # The regular layout's first vertex is at twelve o'clock, radius 34.
  old_x=float(dots[0].get('cx'));old_y=float(dots[0].get('cy'))+34
  for e in items:
   if e.tag in (NS+'line',NS+'circle'):translate(e,icon_x-old_x,y-old_y)
   elif e.get('data-cluster'):
    e.set('x',str(icon_x+34+18));e.set('y',str(y))
    e.set('dominant-baseline','middle')
 for e in group:
  if e.get('data-source')=='Q02' and e.get('data-target')=='Q02':
   label=e.find(NS+'text');label.set('y',str(float(label.get('y'))-10))
  if e.get('data-source')=='Q17' and e.get('data-target')=='Q17':
   label=e.find(NS+'text');label.set('x','278');label.set('y','1238')
 return source

def build(q,source,bit):
 nodes={n['id']:n for n in q['nodes']};clusters={c['id']:c for c in q['clusters']}
 counts=Counter((a['source'],a['target']) for a in q['arrows'])
 name='co-eulerian' if bit else 'eulerian';y0,height=(0,1110) if bit else (1040,1150)
 selected=[];current=None;seen_nodes=set();seen_pairs=set()
 for original in source.find(NS+'g'):
  e=deepcopy(original);tag=e.tag.removeprefix(NS)
  if tag=='rect':continue
  if e.get('data-cluster'):
   current=e.get('data-cluster')
   if clusters[current]['q']!=bit or current not in ALIAS:continue
   e.text=SVG_ALIAS[current];selected.append(e);continue
  if tag=='g' and 'bundle' in e.get('class',''):
   a,b=e.get('data-source'),e.get('data-target');assert nodes[a]['q']==nodes[b]['q']
   if nodes[a]['q']!=bit:continue
   assert int(e.find(NS+'text').text)==counts[a,b]
   seen_pairs.add((a,b));selected.append(e);continue
  if tag=='g' and e.get('class')=='qrg-node':
   nid=e.get('data-node')
   if nodes[nid]['q']!=bit:continue
   seen_nodes.add(nid);e.find(NS+'circle').set('fill','white')
   for t in e.findall(NS+'text'):
    if (t.text or '').startswith('Q'):e.remove(t)
    else:
     t.set('fill','#334155')
     if t.text=='∅':t.text='0'
   selected.append(e);continue
  if tag=='text' and (e.text or '').startswith('q='):continue
  if current and clusters[current]['q']==bit:selected.append(e)
 assert seen_nodes=={n for n in nodes if nodes[n]['q']==bit}
 assert seen_pairs=={pair for pair in counts if nodes[pair[0]]['q']==bit}
 parts=[];colors={}
 def color(c):
  if c in ('none',None):return 'none'
  if not c.startswith('#'):return c
  key='qrgC'+c[1:];colors[key]=c[1:].upper();return key
 def point(x,y):return f'({float(x):.3f},{float(y)-y0:.3f})'
 def path(d):
  tokens=re.findall(r'[MLC]|-?\d+(?:\.\d+)?',d);i=0;out=[]
  while i<len(tokens):
   cmd=tokens[i];i+=1;n={'M':2,'L':2,'C':6}[cmd];v=list(map(float,tokens[i:i+n]));i+=n
   if cmd=='M':out.append(point(*v))
   elif cmd=='L':out.append('-- '+point(*v))
   else:out.append('.. controls '+point(*v[:2])+' and '+point(*v[2:4])+' .. '+point(*v[4:]))
  return ' '.join(out)
 def draw(e,parent=None):
  tag=e.tag.removeprefix(NS)
  if tag=='g':
   for child in e:draw(child,e)
  elif tag=='path':
   assert parent is not None and 'bundle' in parent.get('class','')
   a,b=parent.get('data-source'),parent.get('data-target');iso='iso-bundle' in parent.get('class','')
   parts.append(f'% {a} -> {b}: {counts[a,b]} maps')
   parts.append(f'\\draw[->,>=stealth,draw={color(e.get("stroke"))},line width={".4" if iso else ".55"}pt] {path(e.get("d"))};')
  elif tag=='line':parts.append(f'\\draw[draw={color(e.get("stroke"))},line width=.45pt] {point(e.get("x1"),e.get("y1"))} -- {point(e.get("x2"),e.get("y2"))};')
  elif tag=='circle':parts.append(f'\\draw[draw={color(e.get("stroke"))},fill={color(e.get("fill"))},line width=.7pt] {point(e.get("cx"),e.get("cy"))} circle[radius={float(e.get("r"))*.008:.4f}cm];')
  elif tag=='text':
   x,y=float(e.get('x')),float(e.get('y'));txt=e.text;anchor='center';size=9
   if e.get('data-cluster'):txt=r'\('+ALIAS[e.get('data-cluster')]+r'\)';anchor='west'
   elif parent is not None and parent.get('class')=='qrg-node':
    y-=4;size=8;txt=r'\(\varnothing\)' if txt=='∅' else txt
   else:y-=2
   parts.append(f'\\node[anchor={anchor},text={color(e.get("fill"))},font={{\\fontsize{{{size}}}{{{size+1}}}\\selectfont}},inner sep=0pt] at {point(x,y)} {{{txt}}};')
   e.set('font-size',str(size*4.39))
 for e in selected:draw(e)
 marker='QRG '+name.upper();tikz='% BEGIN GENERATED '+marker+'\n'
 tikz+='\n'.join(r'\definecolor{'+k+'}{HTML}{'+v+'}' for k,v in sorted(colors.items()))+'\n'
 tikz+=r'\begin{tikzpicture}[x=.008cm,y=-.008cm]'+'\n'+rf'\path[use as bounding box] (0,0) rectangle (2000,{height});'+'\n'
 tikz+='\n'.join(parts)+'\n'+r'\end{tikzpicture}'+'\n% END GENERATED '+marker+'\n'
 (ROOT/f'qlc-qrg-quiver6-{name}.tikz').write_text(tikz)
 svg=ET.Element(NS+'svg',{'width':'2000','height':str(height),'viewBox':f'0 {y0} 2000 {height}','role':'img','aria-label':name+' QRG quiver through six vertices'})
 svg.append(deepcopy(source.find(NS+'defs')))
 ET.SubElement(svg,NS+'rect',{'x':'0','y':str(y0),'width':'2000','height':str(height),'fill':'white'})
 group=ET.SubElement(svg,NS+'g',{'font-family':'serif'});group.extend(selected)
 ET.ElementTree(svg).write(ROOT/f'qlc-qrg-quiver6-{name}.svg',encoding='unicode')
 return tikz,{'type':name,'nodes':len(seen_nodes),'bundles':len(seen_pairs),'maps':sum(counts[p] for p in seen_pairs)}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--embed',action='store_true');ap.add_argument('--manuscript',type=Path,default=ROOT/'F2qrg.tex');args=ap.parse_args()
 q=json.loads((ROOT/'qlc-qrg-quiver6.json').read_text());source=ET.parse(ROOT/'qlc-qrg-quiver6-paper.svg').getroot()
 source=prepare_source(source,q)
 assets=[build(q,source,b) for b in [1,0]]
 if args.embed:
  p=args.manuscript;s=p.read_text()
  for tikz,_ in assets:
   start=tikz.splitlines()[0];end=tikz.splitlines()[-1];a=s.index(start);b=s.index(end,a)+len(end);s=s[:a]+tikz.rstrip()+s[b:]
  p.write_text(s)
 report=[r for _,r in assets];assert sum(r['nodes'] for r in report)==len(q['nodes']);assert sum(r['maps'] for r in report)==len(q['arrows'])
 (ROOT/'checks').mkdir(exist_ok=True)
 (ROOT/'checks/quiver-paper-split.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
