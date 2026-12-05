"""Export independent checks of all newly certified bilayer Euclidean poles.

The completed searches and continuum certificates are read, not rerun.
"""
import json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower
from path_a_stage1_a1_r2_interval_census_bank import lo,hi

mp.mp.dps=110;mp.iv.dps=100;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};manifest=[]
def txt(x):return mp.nstr(x,85)
def enc(z):return {'real':txt(mp.re(z)),'imag':txt(mp.im(z))}
def emit(k,v):out[k]=v;(d/'r3_real_verification_inputs.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
for eps in ['0p1','0p01','0p001']:
    prior=json.loads((d/('r3_real_circles8192_eps'+eps+'.json')).read_text());spectra=json.loads((d/('r3_interval_serialized8192_eps'+eps+'.json')).read_text());records=dict(prior['reused_certificates']);records.update({k:v for k,v in prior.items() if k.endswith('_certified')})
    for index,(key,record) in enumerate(sorted(records.items())):
        pop=record['population'];ch=['FW','FR'].index(record['channel']);model=EnclosedTower(spectra,8192,dict(populations())[pop],ch);center=record['comparison_center']['real'];center=mp.mpf(center) if isinstance(center,str) else sum(map(mp.mpf,center))/2;samples=[]
        for z in [center,center+mp.mpf('.1'),center+mp.mpc(0,'.1')]:
            samples.append(dict(enc(z),H=enc(model.H(z,False)),Hprime=enc(mp.diff(lambda v:model.H(v,False),z))))
        payload={'scope':{'epsilon':eps,'population':pop,'channel':record['channel'],'certificate_source':'r3_real_circles8192_eps'+eps+'.json','certificate_key':key,'meaning':'Independent check of the comparison function, not replacement of the actual continuum root by its comparison center.'},'independent_verification_inputs':{'A':txt((lo(model.A)+hi(model.A))/2),'mass_squared':str(model.mass),'finite_positive_midpoints':[txt((lo(x)+hi(x))/2) for x in model.mid],'zero_polynomial':list(map(str,model.pzero)),'positive_polynomial':list(map(str,model.pplus)),'tail_coefficients':[txt((lo(x*w)+hi(x*w))/2) for x,w in zip(model.tail_mid,model.weight_moments)],'scale':model.scale,'sample_points':samples}}
        name='r3_real_verify_input_eps'+eps+'_case'+str(index);path=d/(name+'.json');path.write_text(json.dumps(payload,indent=2)+'\n');entry={'epsilon':eps,'index':index,'input':str(path),'population':pop,'channel':record['channel'],'certificate_key':key};manifest.append(entry);emit(name,entry)
emit('manifest',manifest);emit('coverage',{'comparison_functions':len(manifest),'completed_pole_searches_replayed':False})
