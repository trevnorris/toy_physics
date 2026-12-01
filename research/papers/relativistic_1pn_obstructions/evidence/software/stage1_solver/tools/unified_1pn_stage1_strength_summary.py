"""Compare new weak-field controls to preserved primary orbits, without reruns."""
import argparse,json,hashlib
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();c=json.loads(a.input.read_text());primary=json.loads(Path(c['primary']).read_text());weak=json.loads(Path(c['weak']).read_text());rows=[];fig,ax=plt.subplots(figsize=(7,4))
for n,wn,target in [('S1_rest','S1_weak',-1/6),('EH','EH_weak',1),('linear_beta0','linear_beta0_weak',4/3)]:
 r=next(x for x in primary['rows'] if x['test']=='orbit' and x['name']==n and x['refinement']==2);w=next(x for x in weak['rows'] if x['test']=='orbit' and x['name']==wn and x['refinement']==2)
 row={'name':n,'a_primary':primary['config']['semimajor'],'a_weak':weak['config']['semimajor'],'ratio_primary':r['ratio'],'ratio_weak':w['ratio'],'leading_comparator':target,'offset_weak_over_primary':(w['ratio']-target)/(r['ratio']-target),'weak_energy_error':w['energy_relative_error'],'weak_angular_error':w['angular_relative_error']};rows.append(row);print(json.dumps(row),flush=True)
 ax.plot([1/primary['config']['semimajor'],1/weak['config']['semimajor']],[r['ratio']-target,w['ratio']-target],'o-',label=n)
ax.set(xlabel='GM/(a c²)',ylabel='Measured ratio minus leading comparator',title='Strength control; primary data retained');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(c['figure'],dpi=160)
out={'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'dependency_sha256':{c[k]:hashlib.sha256(Path(c[k]).read_bytes()).hexdigest() for k in ['primary','weak']},'config':c,'rows':rows};a.output.write_text(json.dumps(out,indent=2)+'\n')
