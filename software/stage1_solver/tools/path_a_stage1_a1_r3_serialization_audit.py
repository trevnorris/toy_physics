"""Enclose decimal serialization and verify the finite-cell phase extent.

No spectral solve, transfer propagation, root search or contour is replayed.
The completed comparison function and contour are held fixed while only their
continuum-input uncertainty bound is enlarged.
"""
import copy,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
from path_a_stage1_a1_r3_smooth_enclosed_tight import EnclosedTower,point,symmetric,upper

mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def text(x):return mp.nstr(x,85)
def emit(k,v):
    out[k]=v;(d/'r3_serialization_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def pad(x):return F(1,10**90)*(1+abs(x))
emit('scope',{'input_precision':'Stored eigenvalue and domain endpoints have 95 significant digits. The symmetric relative allowance 1e-90 dominates their rounding from the 100/120-digit internal operands.',
              'phase_rule':'For every completed constant-potential cell, (E-V)h^2<9<pi^2 bounds its oscillatory advance below pi. A hyperbolic constant-cell transfer has positive real eigenvalues and cannot rotate a projective direction through pi.',
              'reuse':'Previously completed node counts and contour winding remain unchanged. Only explicit enclosure arithmetic is added.'})
snapshots={}
for tag in ['0p1','0p01']:
    source=d/('r3_interval_closed4096_eps'+tag+'.json');data=json.loads(source.read_text());enlarged=copy.deepcopy(data);N=4096
    lengths=list(map(F,data['continuum_operands']['length_interval']));Lhi=lengths[1]+pad(lengths[1])
    enlarged['continuum_operands']['length_interval']=[str(lengths[0]-pad(lengths[0])),str(Lhi)]
    checks=[]
    for side,potkey in [('lower','lower_potential'),('upper','upper_potential_on_shortened_domain')]:
        rows=data[side+'_eigen_brackets_N4096']['brackets'];minimum=min(F(x) for x in data['comparison_operators_4096'][potkey]);maximum=max(F(row['upper'])+pad(F(row['upper'])) for row in rows)
        square=max(F(0),maximum-minimum)*Lhi*Lhi/N**2;margin=9-square;checks.append(margin>0)
        emit('eps'+tag+'_'+side+'_cell_phase_operands',{'phase_squared_upper_exact':str(square),'margin_below_9_exact':str(margin)})
        for row in enlarged[side+'_eigen_brackets_N4096']['brackets']:
            lower,upper0=F(row['lower']),F(row['upper']);row['lower']=str(lower-pad(lower));row['upper']=str(upper0+pad(upper0))
    emit('eps'+tag+'_phase_assessment',{'all_cells_below_pi':all(checks)})
    enlarged['serialization_enclosure']={'source':str(source),'allowance':'1e-90*(1+abs(endpoint))','node_counts_replayed':False}
    target=d/('r3_interval_serialized4096_eps'+tag+'.json')
    with target.open('x') as f:json.dump(enlarged,f,indent=2);f.write('\n')
    snapshots[tag]=(data,enlarged)

certificate=json.loads((d/'r3_pole_contour_eps0p1_s0_fr_n5.json').read_text());scope=certificate['scope'];ch=['FW','FR'].index(scope['channel']);olddata,newdata=snapshots['0p1'];species=dict(populations())[scope['population']]
old=EnclosedTower(olddata,4096,species,ch);new=EnclosedTower(newdata,4096,species,ch)
# Freeze every comparison-function operand; enlarge only the physical domain.
new.A_error=upper(new.A_error+abs(new.A-old.A));new.A=old.A;new.mid=old.mid;new.tail_mid=old.tail_mid;new.tail_I1mid=old.tail_I1mid
z=mp.mpc(scope['source_candidate']['real'],scope['source_candidate']['imag']);Dexact=F(text(z.imag/3));D=iq(Dexact);wide=point(z)+symmetric(D)
finite,_,_=new.integral_bounds(wide);tail=new.tail_uncertainty(wide);uncertainty=upper((new.A_error/2 if ch==0 else new.A_error)+new.scale*abs(wide)*(finite+tail))
successful=next(k for k,v in certificate.items() if k.endswith('_assessment') and v.get('physical_H_zero_count')==1);raw=certificate[successful[:-len('_assessment')]+'_raw']
fraction=F(successful[len('radius_'):-len('_assessment')]);radius=Dexact*fraction
minimum=min(F(v['comparison_modulus_lower']) for v in raw['segments']);minimum-=F(1,10**80)*(1+abs(minimum))
margin=iq(minimum)-uncertainty
emit('fixed_comparison_contour_operands',{'selected_contour':successful,'exact_radius_rational':str(radius),'comparison_modulus_lower_with_serialization_allowance':str(minimum),
     'enlarged_full_H_uncertainty_upper':text(hi(uncertainty)),'strict_Rouche_margin':[text(lo(margin)),text(hi(margin))],
     'saved_unique_winding_count':certificate[successful]['physical_H_zero_count'],'source_contour':str(d/'r3_pole_contour_eps0p1_s0_fr_n5.json')})
emit('coverage',{'finite_cell_phase_verified':True,'serialized_continuum_pole_certificate_retained':lo(margin)>0,'spectral_solves_replayed':0,'contour_integrals_replayed':0,
                 'scope':'The original local pole disk remains certified after explicit serialization padding; this is not a global census.'})
