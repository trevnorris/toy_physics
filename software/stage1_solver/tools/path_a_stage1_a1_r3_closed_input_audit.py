"""Audit and pad a completed interval Sturm block; never repeat propagation."""
import argparse,bisect,copy,json
from fractions import Fraction as F
from pathlib import Path

def main():
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--mesh',type=int,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--padded',type=Path,required=True);a=p.parse_args()
    data=json.loads(a.source.read_text());N=a.mesh;out={};pad=lambda x:F(1,10**90)*(1+abs(x))
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('scope',{'source':str(a.source),'mesh':N,'epsilon':data['continuum_operands']['epsilon'],'reuse':'Only exact arithmetic on saved operands. No node propagation, spectrum solve or original verification is replayed.','rounding':'95-digit serialized endpoints enlarged by 1e-90*(1+abs(endpoint)).'})
    enlarged=copy.deepcopy(data);lengths=list(map(F,data['continuum_operands']['length_interval']));Lhi=lengths[1]+pad(lengths[1]);enlarged['continuum_operands']['length_interval']=[str(lengths[0]-pad(lengths[0])),str(Lhi)]
    separation=[];phases=[];discrepancies=[]
    for side,potkey in [('lower','lower_potential'),('upper','upper_potential_on_shortened_domain')]:
        values=sorted(set(F(x) for x in data['comparison_operators_'+str(N)][potkey]));maxV=max(abs(x) for x in values);rows=data[side+'_eigen_brackets_N'+str(N)]['brackets'];checks=[]
        for row in rows:
            for endpoint in ['lower','upper']:
                energy=F(row[endpoint]);j=bisect.bisect_left(values,energy);near=values[max(0,j-1):min(len(values),j+1)];distance=min(abs(energy-v) for v in near);allowance=F(1,10**90)*(1+abs(energy)+maxV)
                checks.append({'n':row['n'],'endpoint':endpoint,'distance_exact':str(distance),'rounding_allowance_exact':str(allowance),'strict_margin_exact':str(distance-allowance)})
        phase2=max(F(0),max(F(r['upper'])+pad(F(r['upper'])) for r in rows)-min(values))*Lhi**2/N**2
        disc=data[side+'_node_count_discrepancies_N'+str(N)];discrepancies.append(disc)
        emit(side+'_operands',{'separation':checks,'maximum_cell_phase_squared_exact':str(phase2),'margin_below_9_exact':str(9-phase2),'node_count_discrepancies':disc})
        ok=all(F(r['strict_margin_exact'])>0 for r in checks);ph=phase2<9;separation.append(ok);phases.append(ph)
        emit(side+'_assessment',{'mixed_sign_fallback_unused':ok,'phase_below_pi':ph})
        for row in enlarged[side+'_eigen_brackets_N'+str(N)]['brackets']:
            left,right=F(row['lower']),F(row['upper']);row['lower']=str(left-pad(left));row['upper']=str(right+pad(right))
    enlarged['serialization_enclosure']={'source':str(a.source),'mesh':N,'allowance':'1e-90*(1+abs(endpoint))','node_counts_replayed':False}
    emit('coverage',{'all_evaluated_transfer_subtractions_strictly_signed':all(separation),'finite_cell_phase_verified':all(phases),'node_count_discrepancies':discrepancies,'spectral_solves_replayed':0})
    if not all(separation+phases):raise ArithmeticError('Closed input audit unresolved; no padded source exported.')
    with a.padded.open('x') as f:json.dump(enlarged,f,indent=2);f.write('\n')

if __name__=='__main__':main()
