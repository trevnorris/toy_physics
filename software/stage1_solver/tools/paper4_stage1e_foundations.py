#!/usr/bin/env python3
"""Fixed E parents: dimensions, exact warped geometry and variational boundary data.
No boundary completion or field equation is supplied as a reduced input.
"""
import argparse,json
from pathlib import Path
import sympy as s

def enc(x):
    if isinstance(x,s.MatrixBase):return enc(x.tolist())
    if isinstance(x,s.Basic):return str(x)
    if isinstance(x,dict):return {str(k):enc(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [enc(v) for v in x]
    return x

def curvature(g,x):
    n=len(x);iv=g.inv();ga={}
    for a in range(n):
        for b in range(n):
            for d in range(n):
                z=s.simplify(sum(iv[a,e]*(s.diff(g[e,d],x[b])+s.diff(g[e,b],x[d])-s.diff(g[b,d],x[e])) for e in range(n))/2)
                if z!=0:ga[a,b,d]=z
    G=lambda a,b,d:ga.get((a,b,d),s.S.Zero)
    # Opposite-Riemann convention: AdS5 R=-20 k^2 with signature +----.
    ri=s.Matrix(n,n,lambda b,d:s.simplify(-sum(s.diff(G(a,b,d),x[a])-s.diff(G(a,b,a),x[d])+sum(G(a,a,e)*G(e,b,d)-G(a,d,e)*G(e,b,a) for e in range(n)) for a in range(n))))
    R=s.simplify(s.trace(iv*ri))
    return ri,R,s.simplify(ri-g*R/2)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text());out={'base_commit':cfg['base_commit'],'time':'x0=c*t is a coordinate rescaling only; evolution is substrate t'}
    def emit(k,v):
        out[k]=enc(v);ar.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    M,L,T,Q=[s.eye(4)[:,i] for i in range(4)];Z=s.zeros(4,1);ed=M-L-2*T;bulk=ed-L;energy=ed+3*L
    c=L-T;hb=M+2*L-T;g5=4*L-M-2*T;g4=3*L-M-2*T;curv=-2*L;cut=-L
    rows={}
    def add(name,val,target):rows[name]={'dimension':val,'target':target,'residual':val-target}
    for name,dim,target in [('E1_bulk_R',4*c-g5+curv,bulk),('E1_bulk_Lambda',4*c-g5+curv,bulk),('E1_brane_R',4*c-g4+curv,ed),('E1_tension',ed,ed),('E1_brane_matter',ed,ed),('E1_crossover',g5-g4,L),('E1_Hlength',-L,-L),('E1_Htime',c-L,-T),('E2_vacuum',ed,ed),('E2_q',M-3*L,M-3*L),('E2_chi_q_term',-M+5*L-2*T+2*(M-3*L),ed),('E2_phi_gradient',2*(M/2+L/2-T-L),ed),('E2_phi_mass',2*(M/2+L/2-T-L),ed),('E2_xi_Rphi2',curv+M+L-2*T,ed),('E2_a0_scale',hb+c+4*cut,ed),('E2_a1_scale',hb+c+2*cut+curv,ed),('E2_a2_scale',hb+c+2*curv,ed),('probe_shift_N',L-T,c),('probe_hTT',Z,Z)]:add(name,dim,target)
    p,q=s.symbols('p q',positive=True);sigdim=energy-p*L;alphadim=(q-1)*L
    add('probe_rim',sigdim+p*L,energy);add('probe_mode_frequency',alphadim+c-q*L,-T);add('probe_mode_energy',hb+alphadim+c-q*L,energy)
    emit('dimensions',{'basis':['M','L','T','Q'],'rows':rows,'count':len(rows),'general_cavity_sigma0':sigdim,'general_alpha_mode':alphadim})
    x0,x1,x2,x3,y=s.symbols('x0 x1 x2 x3 y',real=True);a=s.Function('a')(y);H=s.symbols('H',real=True)
    gg=s.diag(a*a,-a*a*s.exp(2*H*x0),-a*a*s.exp(2*H*x0),-a*a*s.exp(2*H*x0),-1)
    ri,R,Ein=curvature(gg,[x0,x1,x2,x3,y]);A5,A4,La=s.symbols('A5 A4 Lambda5',real=True)
    density=s.simplify(A5*a**4*(R-2*La)) # per dS4 unit coordinate volume
    ap1=s.diff(a,y);ap2=s.diff(a,y,2)
    pnormal=s.diff(density,ap2);pvalue=s.simplify(s.diff(density,ap1)-s.diff(pnormal,y))
    el=s.simplify(s.diff(density,a)-s.diff(s.diff(density,ap1),y)+s.diff(s.diff(density,ap2),y,2))
    kw=s.symbols('k_w',nonnegative=True)
    warp={a:s.exp(-kw*y),ap1:-kw*s.exp(-kw*y),ap2:kw**2*s.exp(-kw*y),H:0}
    emit('E1_geometry',{'metric':gg,'Ricci':ri,'R5':R,'Einstein_00_over_g00':s.simplify(Ein[0,0]/gg[0,0]),'Einstein_55':Ein[4,4],
        'R5_warp':s.simplify(R.subs(warp)),'parent_density_per_dS4_volume':density,'warp_EL':el,
        'boundary_delta_a_prime_coefficient':pnormal,'boundary_delta_a_coefficient':pvalue,
        'brane_potential_variation':s.diff(-s.Symbol('sigma_b')*a**4,a),
        'flat_interval_delta_a_prime_coefficient':pnormal.subs({a:1,ap1:0,ap2:0,H:0}),
        'orientation_note':'Boundary contribution [pvalue delta(a) + pnormal delta(a_prime)] at upper minus lower endpoint. A literal interval EH action and a distributional covering-space action are distinct boundary definitions.'})
    # Separate local thin-wall distribution data; this does not select an interval boundary completion.
    ajump=s.symbols('jump_a_prime');deltaE=s.diff(s.simplify(Ein[0,0]/gg[0,0]),ap2)*ajump
    sig=s.solve(A5*deltaE+s.Symbol('sigma_b')/2,s.Symbol('sigma_b'))
    emit('E1_local_distribution',{'delta_Einstein_tangent':deltaE,'sigma_from_local_delta_equation':sig,'warp_sigma_if_covering_jump_minus_2k':s.simplify(sig[0].subs({a:1,ajump:-2*kw})),
        'bulk_stationary_yy':s.simplify(Ein[4,4]+La*gg[4,4])})
    # Actual q definition depends on inverse-metric determinant through volume.
    vol,F4,eps0,chi,qmin=s.symbols('vol F4 eps0 chi_inv q_min',positive=True);qfield=-F4/vol;eps=eps0+chi*(qfield-qmin)**2/2;Lv=-vol*eps
    vf=s.simplify(s.diff(Lv,F4));vv=s.simplify(s.diff(Lv,vol));qr,dm,mu=s.symbols('q Delta_eps mu_q',real=True)
    energyq=eps0+chi*(qr-qmin)**2/2;grav=s.simplify(energyq-qr*s.diff(energyq,qr)+dm)
    emit('E2_q_variation',{'q_definition':qfield,'parent':Lv,'dL_dF4':vf,'dL_dvolume':vv,'rho_grav':grav,
        'flat_q_branches':s.solve(grav,qr),'eps_second':s.diff(energyq,qr,2),'fixed_mu_q':s.solve(s.diff(energyq,qr)-mu,qr),
        'rho_fixed_mu':s.simplify(grav.subs(qr,qmin+mu/chi)),
        'd_rho_fixed_mu_d_loopshift':s.diff(grav.subs(qr,qmin+mu/chi),dm)})
    emit('completion',{'scope':'Dimension registry, exact warped metric curvature, bare interval boundary variation, local covering-space distribution coefficient, and q parent variation only. No boundary completion selected.'})
if __name__=='__main__':main()
