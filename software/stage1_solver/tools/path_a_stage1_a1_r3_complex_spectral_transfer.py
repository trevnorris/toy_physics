"""Quantitative full-spectrum transfer bound for complex smooth kernels.

The actual local q*I1 coefficient is retained. Only the nonlocal remainder is
compared to the infinite free spectrum. No pole family is inferred here.
"""
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
journal=(D/'r3_complex_spectral_transfer.raw.jsonl').open('x')
def txt(x):return mp.nstr(x,90)
def enc(x):
    if lo(x)==hi(x)==0:return ['0','0']
    pad=mp.mpf('1e-84')*(1+max(abs(lo(x)),abs(hi(x))))
    return [txt(lo(x)-pad),txt(hi(x)+pad)]
def interval(pair):
    a,b=map(F,pair);pad=F(1,10**84)*(1+max(abs(a),abs(b)))
    return iv.mpf([iq(a-pad).a,iq(b+pad).b])
def emit(k,v):
    out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def checkpoint():(D/'r3_complex_spectral_transfer.json').write_text(json.dumps(out,indent=2)+'\n')
prior=json.loads((D/'r3_dirac_outer.json').read_text());polys=json.loads((D/'r3_resolvent_uv_identity_sympy.json').read_text());uv=json.loads((D/'r3_uv_remainder.json').read_text())
emit('proof',{'units':'q=Q^2/kappa^2, z=p^2/kappa^2, omega in c*kappa, and kernels divided by h*kappa^4, h=hbar*c/(32*pi^2).',
    'reference':'K_ref(q)=q times the ACTUAL local I1 coefficient plus the exact free-theta nonlocal part and its exact zero/first-free-mode corrections. No local coupling is adjusted. The bound here applies to K_actual-K_ref, so a local q term must never be omitted from a subsequent dominant-balance analysis.',
    'interpolation':'For each positive mode, integrate the exact complex mass derivative along lambda_n(theta)=(1-theta)*a(n+1)^2+theta*lambda_n. Both endpoint spectra are ordered; interpolation preserves ordering. The common Schwinger square shift S=m^2+u+v lies in[0,9/4].',
    'spacing':'For integers j>=N0, D(j)<=a*j/4, 2<=a*j/4 and D(j)/j decreasing imply lambda_(j-1)(theta) in[a*j^2-2,a*j^2+D(j)] and successive gaps at least a*j. The conditions on N0 are emitted before their assessment.',
    'resonant_band':'Let U=|z|. For lambda(theta)+S in[U/16,U], the recorded U0 excludes all j<N0. Bounds (a/2)j^2<=lambda(theta)<=(5a/4)j^2 imply sqrt[U/(40a)]<=j<=sqrt[2U/a]. Thus the nodes4(lambda+S) are separated by d>=4sqrt(aU/40), and their mass displacement is at most Dmax=D(N0)+beta*log(sqrt(2U/a)/N0).',
    'near_bound':'For p>1, the singular mass-distance sum is at most (16Dmax/U)*U^p*[2b^(-p)+Cp/d*b^(1-p)], b=|Im z|. Use Cp<=2[1+1/(p-1)] by splitting the node-bound integral at1; no special-function approximation is required.',
    'far_bound':'Outside the resonant band U/|z-4(lambda+S)|<=4/3. The rest of the mass-distance integral is bounded by (4/3)^p times the already certified complete logarithmic spectral distance. Adding the near bound gives T_p.',
    'kernel_bound':'Using the complex derivative lemma, |Delta K_E/h| <= |scale|*[512|p0| T_(5/2)+(160|p2|+480|p4|) T_(3/2)], with scale=1 for spin2 and-6 for spin0. The hJ2 exponent1/2 is conservatively increased to3/2 inside max(1,x^p). These polynomials are the full positive-KK multiplicities.',
    'scope':'Full continuum spectral transfer only. The free-theta complex asymptotic remainder, population-specific pole disks and global census remain unproved. In particular a nonzero actual local q coefficient can dominate the proposed oscillatory term; it must be retained.'})
spacing_rows=[]
for tag,eps in [('0p1',F(1,10)),('0p01',F(1,100)),('0p001',F(1,1000))]:
    e=iq(eps);L=2*iv.ln(iv.sqrt((1+e)/e)+iv.sqrt((1+e)/e+1));a=(iv.pi/L)**2;alpha=e/(1+e);C=4*alpha*L;beta=4*C/L
    found=None
    for power in range(7,40):
        N0=2**power;k2=a*iq(F(N0,N0-1))**2+8*alpha/N0+iq(F(2,N0*N0));D0=2+2*C/L+beta*iv.ln(iv.sqrt(k2)*L*N0/2)
        margins=[a*N0/4-D0,a*N0/4-2,D0-beta,a*N0*N0/2-2]
        emit('eps'+tag+'_N'+str(N0)+'_raw',{'N0':N0,'L':enc(L),'a':enc(a),'D0':enc(D0),'beta':enc(beta),'margins':list(map(enc,margins))})
        valid=all(lo(x)>0 for x in margins);emit('eps'+tag+'_N'+str(N0)+'_assessment',{'uniform_spacing_conditions':valid})
        if valid:found=(N0,D0);break
    if found is None:emit('eps'+tag+'_unresolved',{'spacing_conditions_not_certified':True});checkpoint();continue
    N0,D0=found;rawU=max(hi(40*a*N0*N0),hi(32*(a*N0*N0+D0+iq(F(9,4)))),mp.mpf(72));U0=1
    while U0<=rawU:U0*=2
    distance=iq(F(3,14))*interval(prior['eps'+tag+'_m0_operands']['Cdelta'])
    row={'epsilon':str(eps),'L':enc(L),'a':enc(a),'N0':N0,'D0':enc(D0),'beta':enc(beta),'U_threshold':U0,'complete_log_distance_upper':enc(distance),'base_mass_range_squared':['0','1/4'],'Schwinger_shift_upper':'9/4'}
    emit('eps'+tag+'_spacing_certificate',row);spacing_rows.append(row)
    for Xint in [10**3,10**4,10**6,10**8,10**12,10**24]:
        X=iq(Xint);eta=iv.ln(X)/(2*L);U=X*X+eta*eta;b=2*X*eta;nupper=iv.sqrt(2*U/a);Dmax=D0+beta*iv.ln(nupper/N0);spacing=4*iv.sqrt(a*U/40)
        emit('eps'+tag+'_X'+str(Xint)+'_input',{'Re_omega':Xint,'Im_omega':enc(eta),'U':enc(U),'Im_z':enc(b),'Dmax':enc(Dmax),'node_spacing_lower':enc(spacing),'domain_margin':enc(U-U0)})
        valid=lo(U-U0)>0 and lo(b)>0;emit('eps'+tag+'_X'+str(Xint)+'_domain',{'transfer_domain_verified':valid})
        if not valid:continue
        Ts={}
        for pp in [F(3,2),F(5,2)]:
            p=iq(pp);cp=iq(2*(1+F(1,pp-1)));near=16*Dmax/U*U**p*(2/b**p+cp/spacing*b**(1-p));total=iq(F(4,3))**p*distance+near;Ts[pp]=total
            emit('eps'+tag+'_X'+str(Xint)+'_p'+str(pp),{'near_bound':enc(near),'far_plus_near_bound':enc(total),'node_integral_constant_upper':str(2*(1+F(1,pp-1)))})
        for key,polyrow in polys.items():
            if '_positive_KK_' not in key or key.endswith('_saved_comparison'):continue
            name,ch=key.split('_positive_KK_');p0,p2,p4=map(F,polyrow['polynomial']);scale=1 if ch=='FW' else 6
            err=scale*(512*iq(abs(p0))*Ts[F(5,2)]+(160*iq(abs(p2))+480*iq(abs(p4)))*Ts[F(3,2)])
            local=uv['eps'+tag+'_'+name+'_'+ch+'_operands']['Alinear']
            emit('eps'+tag+'_'+name+'_'+ch+'_X'+str(Xint),{'positive_polynomial':polyrow['polynomial'],'actual_local_q_coefficient':local,'full_nonlocal_spectral_error_bound':enc(err),
                'error_over_Re_omega':enc(err/X),'error_over_log_Re_omega':enc(err/iv.ln(X)),
                'meaning':'A transfer error bound, not a pole condition; the retained local term may be the dominant term.'})
    checkpoint()
emit('coverage',{'thickness_spacing_certificates':len(spacing_rows),'population_exterior_pole_certificates':0,'free_theta_asymptotics_complete':False,'global_census_complete':False,'independent_verification_complete':False});checkpoint();journal.close()
