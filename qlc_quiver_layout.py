"""Collision-aware vector layout for the six-vertex QRG atlas."""
import collections,html,math

WIDTH,HEIGHT,STEP=2000,2180,10

def bezier(p,t):
 u=1-t
 return (u**3*p[0][0]+3*u*u*t*p[1][0]+3*u*t*t*p[2][0]+t**3*p[3][0],u**3*p[0][1]+3*u*u*t*p[1][1]+3*u*t*t*p[2][1]+t**3*p[3][1])
def sample_polyline(points,step=3):
 out=[]
 for a,b in zip(points,points[1:]):
  n=max(1,math.ceil(math.dist(a,b)/step))
  out.extend((a[0]+(b[0]-a[0])*i/n,a[1]+(b[1]-a[1])*i/n) for i in range(n))
 return out+[points[-1]]
def inrect(p,r,pad=0):return r[0]-pad<=p[0]<=r[2]+pad and r[1]-pad<=p[1]<=r[3]+pad

def build_svg(q,alias,paper=False):
 frame_active=420 if paper else 340;frame_other=450 if paper else 430;frame_height=260 if paper else 220;canvas_height=2220 if paper else HEIGHT
 nodes={n['id']:n for n in q['nodes']};counts=collections.Counter((e['source'],e['target']) for e in q['arrows'])
 positions={'C01':(820,425),'C03':(820,45),'C05':(160,125),'C18':(1480,125),'C12':(1480,690),'C21':(820,800),'C20':(160,690),'C10':(160,1070),'C02':(1040,1070)}
 remaining=[c['id'] for c in q['clusters'] if c['id'] not in positions]
 for i,cid in enumerate(remaining):positions[cid]=(20+490*(i%4),1370+280*(i//4))
 points={nid:(positions[c['id']][0]+(110+(85 if paper else 80)*i if c['id'] in remaining else (170 if paper else 140)+(115 if paper else 100)*i),positions[c['id']][1]+(210 if paper and c['id']=='C01' else 150 if paper else 130)) for c in q['clusters'] for i,nid in enumerate(c['nodes'])}
 rects=[];icons={};node_labels={}
 radii={nid:40 if paper and nid=='Q01' else 32 if nid=='Q01' else 23 if paper else 17 for nid in nodes}
 for c in q['clusters']:
  x,y=positions[c['id']];w=frame_other if c['id'] in remaining else frame_active
  title_width=min(w-24,len(c['id']+' · '+alias[c['id']])*(12 if paper else 8.2)+12)
  rects.extend([(x+8,y+(5 if paper else 10),x+12+title_width,y+(50 if paper else 37),'title'),(x+w-(156 if paper else 116),y+(5 if paper else 10),x+w-8,y+(50 if paper else 37),'metadata')])
  icons[c['id']]=(x+(60 if paper else 50),y+(100 if paper else 75))
  ix,iy=icons[c['id']];extent=42 if paper else 32
  rects.append((ix-extent,iy-extent,ix+extent,iy+extent,'graph'))
  for nid in c['nodes']:
   nx,ny=points[nid];rects.append((nx-radii[nid]-7,ny-radii[nid]-7,nx+radii[nid]+7,ny+radii[nid]+7,nid))
 def intersects(box,r,pad=3):return not(box[2]<r[0]-pad or box[0]>r[2]+pad or box[3]<r[1]-pad or box[1]>r[3]+pad)
 def angular_gap(a,b):return abs((a-b+math.pi)%(2*math.pi)-math.pi)
 pairs=[('Q04','Q06'),('Q04','Q30'),('Q20','Q30'),('Q17','Q02')]
 pairs+=sorted((pair for pair in counts if pair[0]=='Q01' and pair[1]!='Q01'),key=lambda pair:math.atan2(points[pair[1]][1]-points[pair[0]][1],points[pair[1]][0]-points[pair[0]][0]))
 pairs += [('Q11','Q12'),('Q12','Q11')]
 pairs=[pair for pair in pairs if pair[0] in points and pair[1] in points and pair in counts]
 bearings=collections.defaultdict(list)
 for a,b in pairs:
  sx,sy=points[a];tx,ty=points[b];angle=math.atan2(ty-sy,tx-sx)
  bearings[a].append(angle);bearings[b].append(angle+math.pi)
 # Place node identifiers in free angular gaps rather than blocking every
 # lower contact point on the circle.
 for nid,(x,y) in points.items():
  options=[]
  for radius in ([72,84,96] if paper else [64,72,80] if nid=='Q01' else [44,52,62]):
   for degrees in range(0,360,5):
    angle=math.radians(degrees);lx=x+radius*math.cos(angle);ly=y+radius*math.sin(angle)
    box=(lx-(35 if paper else 24),ly-(22 if paper else 11),lx+(35 if paper else 24),ly+(22 if paper else 7))
    if any(intersects(box,r) for r in rects):continue
    gap=min((angular_gap(angle,b) for b in bearings[nid]),default=math.pi)
    options.append((-gap+radius/1000,lx,ly,box))
  assert options,('No clear node name',nid)
  _,lx,ly,box=min(options);node_labels[nid]=(lx,ly+2);rects.append((*box,'node label'))
 routes={};route_samples={};contacts=collections.defaultdict(list)
 for a,b in pairs:
  sx,sy=points[a];tx,ty=points[b];dx,dy=tx-sx,ty-sy;length=math.hypot(dx,dy);ux,uy=dx/length,dy/length;vx,vy=-uy,ux
  options=[]
  offsets=[0]+[v for h in range(12,721,12) for v in (h,-h)]
  # Each cubic is independent. Its contact angles are derived from its
  # own tangents, with no shared grid paths or fixed-side ports.
  for h in offsets:
   for skew in [0,24,-24,48,-48,96,-96]:
    c1=(sx+dx/3+(h+skew)*vx,sy+dy/3+(h+skew)*vy)
    c2=(tx-dx/3+(h-skew)*vx,ty-dy/3+(h-skew)*vy)
    aa=math.atan2(c1[1]-sy,c1[0]-sx);bb=math.atan2(c2[1]-ty,c2[0]-tx)
    if any(angular_gap(aa,t)<math.radians(8) for t in contacts[a]) or any(angular_gap(bb,t)<math.radians(8) for t in contacts[b]):continue
    p=[(sx+(radii[a]+2)*math.cos(aa),sy+(radii[a]+2)*math.sin(aa)),c1,c2,(tx+(radii[b]+2)*math.cos(bb),ty+(radii[b]+2)*math.sin(bb))]
    samples=[bezier(p,i/160) for i in range(161)]
    if any(inrect(z,r,4) for z in samples for r in rects if r[4] not in (a,b)):continue
    # Prefer short, shallow curves; avoid near-coincident runs of different
    # arrows, including arrows sharing a source or target.
    near=0
    for oldpair,old in route_samples.items():
     for z in samples[8:-8:4]:
      if min(math.dist(z,w) for w in old[8:-8:4])<5:near+=1
    if near>3:continue
    score=abs(h)+abs(skew)*.4+near*30
    options.append((score,p,samples,aa,bb))
   if options and abs(h)>min(o[0] for o in options)+60:break
  assert options,('No independent smooth route',a,b,[(nid,[round(math.degrees(t),1) for t in contacts[nid]]) for nid in (a,b)],node_labels[a],node_labels[b])
  _,p,samples,aa,bb=min(options,key=lambda o:o[0]);routes[a,b]=(p,None);route_samples[a,b]=samples;contacts[a].append(aa);contacts[b].append(bb)
 # Counts sit beside their own curves, away from every other curve and text.
 all_route_samples=sum(route_samples.values(),[])
 for (a,b),(p,_) in list(routes.items()):
  options=[]
  for t in [.5,.6,.4,.7,.3]:
   z=bezier(p,t);before=bezier(p,t-.005);after=bezier(p,t+.005);dx,dy=after[0]-before[0],after[1]-before[1];length=math.hypot(dx,dy)
   for distance in ([33,42,55,70,90] if paper else [25,33,42]):
    for side in [1,-1]:
     lx=z[0]-side*dy/length*distance;ly=z[1]+side*dx/length*distance;box=(lx-(24 if paper else 14),ly-(21 if paper else 12),lx+(24 if paper else 14),ly+(21 if paper else 6))
     if any(intersects(box,r,4) for r in rects):continue
     if any(inrect(w,box,6) for w in all_route_samples):continue
     options.append((abs(t-.55)*100+distance,lx,ly,box))
  assert options,('No clear arrow count',a,b)
  _,lx,ly,box=min(options);rects.append((*box,'arrow count'));routes[a,b]=(p,(lx,ly))
 loops={};loop_samples=[];loop_labels={}
 for nid,(x,y) in points.items():
  options=[]
  for degrees in range(0,360,5):
   angle=math.radians(degrees);ux,uy=math.cos(angle),math.sin(angle);vx,vy=-uy,ux
   for size in ([85,100,115,130,145] if paper and nid=='Q01' else [55,70,85,100,115,130,145] if paper else [70,85,100]):
    p=[(x+(radii[nid]+.5)*ux+4*vx,y+(radii[nid]+.5)*uy+4*vy),(x+size*ux+10*vx,y+size*uy+10*vy),(x+size*ux-10*vx,y+size*uy-10*vy),(x+(radii[nid]+.5)*ux-4*vx,y+(radii[nid]+.5)*uy-4*vy)]
    samples=[bezier(p,i/100) for i in range(101)]
    if any(inrect(z,r,3) for z in samples for r in rects if r[4]!=nid):continue
    if any(min(math.dist(z,w) for w in all_route_samples+loop_samples)<(2.5 if math.dist(z,(x,y))<radii[nid]+14 else 5) for z in samples[::3]):continue
    for axial,lateral in ([(size*.95+16,0),(size*.55,45),(size*.55,-45),(size*.8,50),(size*.8,-50),(size+35,0)] if paper else [(size*.95+16,0),(size*.55,27),(size*.55,-27)]):
     lx=x+axial*ux+lateral*vx;ly=y+axial*uy+lateral*vy;box=(lx-(33 if paper else 15),ly-(21 if paper else 12),lx+(33 if paper else 15),ly+(21 if paper else 6))
     if any(intersects(box,r,3) for r in rects):continue
     if any(inrect(w,box,5) for w in all_route_samples+loop_samples+samples):continue
     gap=min((angular_gap(angle,t) for t in contacts[nid]),default=math.pi)
     options.append((size-gap*10,p,samples,lx,ly,box))
  assert options,('No free self-loop',nid)
  _,p,samples,lx,ly,box=min(options,key=lambda o:o[0]);loops[nid]=p;loop_samples.extend(samples);loop_labels[nid]=(lx,ly);rects.append((*box,'loop count'))
 iso_paths={};iso_labels={};iso_samples=[]
 for pair in [('Q11','Q12'),('Q12','Q11')]:
  if pair not in routes:continue
  p,label=routes.pop(pair);iso_paths[pair]=p;iso_labels[pair]=label;iso_samples.extend(route_samples[pair])
 def cubic(p):return 'M%.2f %.2f C%.2f %.2f %.2f %.2f %.2f %.2f'%tuple(v for point in p for v in point)
 view_y=0
 if q.get('selection','both')!='both' and q['clusters']:
  view_y=min(positions[c['id']][1] for c in q['clusters'])-30
  canvas_height=max(positions[c['id']][1] for c in q['clusters'])+frame_height+100
 parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{canvas_height-view_y}" viewBox="0 {view_y} {WIDTH} {canvas_height-view_y}" role="img" aria-label="Disconnected quiver of graph QRGs through six vertices"><defs>']
 for name,color in [('arrow','#7c3aed'),('bluearrow','#0369a1'),('isoarrow','#64748b')]:parts.append(f'<marker id="{name}" markerUnits="userSpaceOnUse" markerWidth="10" markerHeight="6" viewBox="0 0 8 8" preserveAspectRatio="none" refX="7" refY="4" orient="auto"><path d="M0 0 L8 4 L0 8 Z" fill="{color}"/></marker>')
 parts.append(f'</defs><rect width="{WIDTH}" height="{canvas_height}" fill="white"/><g font-family="Arial,sans-serif">')
 for c in q['clusters']:
  x,y=positions[c['id']];w=frame_other if c['id'] in remaining else frame_active;color='#7c3aed' if c['q'] else '#0369a1'
  parts.append(f'<rect class="cluster" data-cluster="{c["id"]}" x="{x}" y="{y}" width="{w}" height="{320 if paper and c['id']=='C01' else frame_height}" rx="12" fill="#fafafa" stroke="{color}" stroke-width="1.5"/>')
 def arrow(a,b,d,label,iso=False):
  color='#64748b' if iso else '#0369a1' if nodes[a]['q']==0 else '#7c3aed';marker='isoarrow' if iso else 'bluearrow' if nodes[a]['q']==0 else 'arrow';cls='bundle iso-bundle' if iso else 'bundle';x,y=label
  parts.append(f'<g class="{cls}" data-source="{a}" data-target="{b}"><title>{a} → {b}: {counts[a,b]} vertex maps</title><path d="{d}" fill="none" stroke="{color}" stroke-width="{1.4 if iso else 2}" marker-end="url(#{marker})"/><text x="{x:.2f}" y="{y+2:.2f}" text-anchor="middle" fill="{color}" font-size="14">{counts[a,b]}</text></g>')
 for (a,b),(path,label) in routes.items():arrow(a,b,cubic(path),label)
 for nid,p in loops.items():arrow(nid,nid,cubic(p),loop_labels[nid],True)
 for (a,b),p in iso_paths.items():arrow(a,b,cubic(p),iso_labels[a,b],True)
 for c in q['clusters']:
  cid=c['id'];x,y=positions[cid];w=frame_other if cid in remaining else frame_active;color='#7c3aed' if c['q'] else '#0369a1'
  parts.append(f'<text class="cluster" data-cluster="{cid}" x="{x+12}" y="{y+27}" font-size="15" font-weight="bold" fill="{color}">{cid} · {html.escape(alias[cid])}</text><text x="{x+w-(152 if paper else 112)}" y="{y+27}" font-size="12" fill="#475569">q={c["q"]} · d*={c["alpha_dimension"]}</text>')
  ix,iy=icons[cid];pp=[(ix+(34 if paper else 24)*math.cos(-math.pi/2+2*math.pi*v/c['n']),iy+(34 if paper else 24)*math.sin(-math.pi/2+2*math.pi*v/c['n'])) for v in range(c['n'])]
  for a,b in c['edges']:
   ax,ay=pp[a];bx,by=pp[b];parts.append(f'<line x1="{ax:.2f}" y1="{ay:.2f}" x2="{bx:.2f}" y2="{by:.2f}" stroke="#94a3b8"/>')
  for px,py in pp:parts.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="{4 if paper else 3}" fill="#334155"/>')
  for nid in c['nodes']:
   n=nodes[nid];nx,ny=points[nid];bits=''.join(map(str,n['alpha_parameters'])) or '∅';stroke='#16a34a' if n['flat'] else '#64748b';filled=any(n['alpha_parameters']);lx,ly=node_labels[nid]
   parts.append(f'<g class="qrg-node" data-node="{nid}"><title>{nid}: α parameters {bits}; click for incoming and outgoing maps</title><circle cx="{nx}" cy="{ny}" r="{radii[nid]}" fill="{color if filled else "white"}" stroke="{stroke}" stroke-width="2.5"/><text x="{nx}" y="{ny+4}" text-anchor="middle" font-size="11" fill="{"white" if filled else color}">{bits}</text><text x="{lx}" y="{ly}" text-anchor="middle" font-size="12" fill="#334155">{nid}</text></g>')
 parts.append('</g></svg>')
 # Expose the geometry for repeatable collision checks without a browser.
 audit={'points':points,'rectangles':rects,'routes':{a+'->'+b:v for (a,b),v in routes.items()},'route_samples':{a+'->'+b:v for (a,b),v in route_samples.items()},'loops':loops,'iso_paths':{a+'->'+b:v for (a,b),v in iso_paths.items()},'loop_samples':loop_samples,'iso_samples':iso_samples}
 return ''.join(parts),audit
