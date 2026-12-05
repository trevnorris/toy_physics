"""Audit completed outward Sturm certificates without replaying their transfers."""
import argparse
import bisect
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp

def main():
    p=argparse.ArgumentParser();p.add_argument('--brackets',type=Path,required=True);p.add_argument('--mesh',type=int,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    mp.mp.dps=100;data=json.loads(a.brackets.read_text());out={};N=a.mesh
    def text(x):return mp.nstr(mp.mpf(x.numerator)/x.denominator,90)
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('scope',{'source':str(a.brackets),'mesh':N,'epsilon':data['continuum_operands']['epsilon'],
                 'purpose':'Determine whether the mixed-sign transfer fallback was ever needed in the completed interval characteristic evaluations. No node count or eigenvalue is recomputed.',
                 'rounding_allowance':'Stored energies have 95 significant decimal digits, while interval arithmetic used 100. An allowance 10^-90*(1+|E|+max|V|) dominates both the stored-energy rounding and the elementary subtraction roundoff.'})
    operators=data['comparison_operators_'+str(N)];results=[]
    for side,key in [('lower','lower_potential'),('upper','upper_potential_on_shortened_domain')]:
        values=sorted(set(F(x) for x in operators[key]));maxV=max(abs(x) for x in values);rows=data[side+'_eigen_brackets_N'+str(N)]['brackets'];records=[]
        for row in rows:
            for endpoint in ['lower','upper']:
                energy=F(row[endpoint]);j=bisect.bisect_left(values,energy);near=values[max(0,j-1):min(len(values),j+1)];distance=min(abs(energy-v) for v in near);allowance=F(1,10**90)*(1+abs(energy)+maxV)
                records.append({'n':row['n'],'endpoint':endpoint,'minimum_exact_distance_to_a_cell_potential':str(distance),
                                'rounding_allowance':str(allowance),'strict_separation_margin':str(distance-allowance)})
                results.append(distance>allowance)
        emit(side+'_distance_operands',records)
        emit(side+'_assessment',{'evaluated_endpoints':len(records),'mixed_sign_fallback_unused':all(F(r['strict_separation_margin'])>0 for r in records),
                                  'node_count_discrepancies':data[side+'_node_count_discrepancies_N'+str(N)]})
    lower=data['lower_eigen_brackets_N'+str(N)]['brackets'];upper=data['upper_eigen_brackets_N'+str(N)]['brackets'];bounds=[]
    for n in range(1,len(lower)):
        left=max(F(0),F(lower[n]['lower']));right=F(upper[n]['upper']);bounds.append({'n':n,'lower':str(left),'upper':str(right),'width':text(right-left)})
    emit('physical_positive_eigenvalue_bounds',bounds)
    emit('coverage',{'all_evaluated_transfer_subtractions_strictly_signed':all(results),'endpoints_audited':len(results),
                     'conditional_fallback': 'The unused mixed-sign Taylor branch is not relied upon. Its first-term remainder formula is not promoted as a general bound.',
                     'zero_mode':'lambda_0=0 from the separately verified exact factorization and boundary conditions.'})

if __name__=='__main__':main()
