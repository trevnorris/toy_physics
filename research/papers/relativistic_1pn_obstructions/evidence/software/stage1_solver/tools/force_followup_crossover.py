"""Locate mismatch crossover on log scale, without overflowing physical L."""
import argparse,json
from pathlib import Path
import mpmath as m
ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True,help='Density result JSON or follow-up manifest supplying tested density jumps');ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();data=json.loads(args.input.read_text());data=data['runs']['density']['measurements'] if 'runs' in data else data;deltas=sorted({r['delta'] for r in data['rows'] if r['test']=='density_mismatch' and r['delta']>0});m.mp.dps=40
rows=[];local=m.sqrt(m.pi)/(12*m.pi**2)
for d in deltas:
 delta=m.mpf(str(d))
 def bulk(logL):return delta**2*m.e1((2*m.pi*m.exp(-logL))**2)/(12*m.pi**2)
 guess=m.sqrt(m.pi)/(2*delta**2)+m.log(2*m.pi)+m.euler/2
 logL=m.findroot(lambda x:bulk(x)-local,(guess,guess+1))
 r={'delta':float(delta),'log10_L_equal_bulk_and_local_limit':float(logL/m.log(10)),'bulk_mass':float(bulk(logL)),'local_infinite_mass':float(local),'residual':float(bulk(logL)-local)}
 print(json.dumps(r),flush=True);rows.append(r);assert abs(bulk(logL)-local)<m.mpf('1e-30')
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(rows,indent=2)+'\n')
