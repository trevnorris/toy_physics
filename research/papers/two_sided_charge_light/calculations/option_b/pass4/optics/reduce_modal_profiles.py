#!/usr/bin/env python3
"""Scalar profile/census summaries from completed modal JSON; no eigensolve."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();source=json.loads(a.input.read_text())
    out={'status':'running','source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),
         'scope':'Author-written reduction of completed profiles; frequency-window counts are descriptive finite-grid counts, not a continuum density or branch-identification proof',
         'cases':{}}
    for name,c in source['cases'].items():
        p=c['carrier_mode']['profile']; H=c['config']['H0']; omega2=c['carrier_mode']['omega2']
        u=[math.hypot(re,im) for re,im in zip(p['U']['real'],p['U']['imag'])]
        center=min(range(len(u)),key=lambda j:abs(p['normal_coordinate'][j]))
        ui=p['U_inertia_density']; tx=p['theta_x_inertia_density']; tw=p['theta_w_inertia_density']
        census=c['census']; mode_lists={}
        for low,high in [(0.8,1.2),(0.5,1.5)]:
            indices=[j for j,ev in enumerate(census['omega2']) if low*low*omega2<=ev<=high*high*omega2]
            mode_lists[str(low)+'_to_'+str(high)]={'relative_frequency_interval':[low,high],'count':len(indices),
                'modes':[{'index':j,'omega2':census['omega2'][j],'relative_frequency':math.sqrt(census['omega2'][j]/omega2),
                          'core_U_inertia_fraction':census['core_U_inertia_fractions'][j],
                          'reference_inertia_fraction':census['reference_inertia_fractions'][j],
                          'U_peak_normal_coordinate':census['U_peak_normal_coordinates'][j]} for j in indices]}
        out['cases'][name]={'U_peak_abs':max(u),'U_center_abs':u[center],'peak_to_center_ratio':max(u)/u[center],
                           'peak_normal_coordinate':p['normal_coordinate'][u.index(max(u))],
                           'U_slab_inertia_fraction_including_faces':sum(v for x,v in zip(p['normal_coordinate'],ui) if abs(x)<=H/2),
                           'reference_slab_inertia_fraction_including_faces':sum(v for x,v in zip(p['normal_coordinate'],tx) if abs(x)<=H/2)+sum(v for x,v in zip(p['normal_edge_coordinate'],tw) if abs(x)<=H/2),
                           'U_core_inertia_fraction':p['core_U_inertia_fraction'],
                           'reference_total_inertia_fraction':p['reference_inertia_fraction'],'census_frequency_windows':mode_lists,
                           'max_normal_profile_imaginary_U':max(abs(v) for v in p['U']['imag'])}
    out['status']='completed' if source.get('status')=='completed' else 'incomplete_input'
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(out,indent=2,allow_nan=True)+'\n')
    print(json.dumps(out,allow_nan=True),flush=True)
    if source.get('status')!='completed':raise SystemExit('Input incomplete; raw reduction retained')


if __name__=='__main__':main()
