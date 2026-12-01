"""Digitize vector polylines in Lee et al. 2020 Fig.5; not a likelihood reconstruction."""
import argparse,json,re,hashlib,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();c=json.loads(a.input.read_text());root=ET.parse(c['svg']);chains=[];chain=[]
for e in root.iter():
 if e.tag.endswith('path') and e.get('stroke')==c['color'] and e.get('stroke-width')==c['width'] and e.get('fill')=='none' and c['transform_fragment'] in e.get('transform',''):
  q=re.fullmatch(r'M ([\d.\-]+) ([\d.\-]+) L ([\d.\-]+) ([\d.\-]+)\s*',e.get('d',''))
  if not q:continue
  x1,y1,x2,y2=map(float,q.groups())
  if chain and np.linalg.norm(np.array(chain[-1])-[x1,y1])<1e-5:chain.append([x2,y2])
  else:
   if chain:chains.append(chain)
   chain=[[x1,y1],[x2,y2]]
if chain:chains.append(chain)
rows=[]
for i,ch in enumerate(chains):
 z=np.array(ch)
 if len(z)<8 or z[:,0].ptp()<400 or not np.all(np.diff(z[:,0])>0):continue
 lx=np.log10(c['lambda_left'])+(z[:,0]-c['x_left'])/(c['x_right']-c['x_left'])*np.log10(c['lambda_right']/c['lambda_left'])
 ly=-3+(z[:,1]-c['y_bottom'])/c['y_decade']
 row={'chain':i,'points':len(z),'svg_xy':ch,'lambda_m':(10**lx).tolist(),'alpha_abs_95_plot':(10**ly).tolist()};rows.append(row)
 print(json.dumps({'chain':i,'points':len(z),'endpoints':[[10**lx[0],10**ly[0]],[10**lx[-1],10**ly[-1]]],'lambda_at_alpha1_m':float(10**np.interp(0,ly[::-1],lx[::-1]))}),flush=True)
out={'config':c,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'svg_sha256':hashlib.sha256(Path(c['svg']).read_bytes()).hexdigest(),'curves':rows,'scope':'Published vector figure digitization; plotted 95% curves, not tabulated experiment likelihood. Axis/text coordinates pinned from source PDF; no fit to expected crossing.'};a.output.write_text(json.dumps(out,indent=2)+'\n')
