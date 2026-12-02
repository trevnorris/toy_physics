#!/usr/bin/env python3
"""Parent geometric variation supplying junction coefficients and conformal normalization."""
import argparse,itertools,json
from pathlib import Path
import sympy as s
from paper4_stage1e_foundations import curvature,enc
from paper4_stage1e_brane import linear_einstein

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ar=ap.parse_args();cfg=json.loads(ar.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit(k,v):
        out[k]=enc(v);ar.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    t,x,y,z,yy=s.symbols('x0 x y z y5',real=True);eta=s.diag(1,-1,-1,-1);et5=s.diag(1,-1,-1,-1,-1);pairs=[(i,j) for i in range(4) for j in range(i,4)];v=s.symbols('K0:10');K=s.zeros(4)
    for value,(i,j) in zip(v,pairs):K[i,j]=value;K[j,i]=value
    h=s.zeros(5);h[:4,:4]=yy**2*K/2
    Eg=linear_einstein(et5,h,[t,x,y,z,yy]);coeff=Eg[:4,:4].subs(yy,0)
    # In a reflected Gaussian-normal metric, [g']=4 K; g'' contains this delta coefficient.
    distribution=4*coeff;tr=s.simplify(s.trace(eta*distribution));A5,A4,H,ep=s.symbols('A5 A4 H branch_sign',real=True)
    emit('Israel_from_parent_distribution',{'normal_second_derivative_tensor':K,'Einstein_distribution_coefficient':coeff,'after_Z2_jump_gprime_equals_4K':distribution,'trace':tr,'comparison_to_extrinsic_tensor':(distribution+2*(K-eta*s.trace(eta*K))).applyfunc(s.simplify),'junction_equation_convention':'A5*Einstein_delta + A4*G4 = -T_total/2, including vacuum tension. Hence 2 A5 (K_mu_nu-K g_mu_nu)-A4 G4=T_total/2.'})
    # Shape displacement: embedding X=(x,xi(x)), normal chosen for K=.5 g_y.
    # At a flat point, -n_M(embedding second derivative+connection) yields +xi_mn.
    S=s.Matrix(4,4,lambda i,j:s.Symbol('xi_'+str(min(i,j))+str(max(i,j))))
    normals=s.Matrix([0,0,0,0,-1]);embedding2=[s.zeros(4) for _ in range(5)];embedding2[4]=S
    shape=s.Matrix(4,4,lambda i,j:-sum(normals[a]*embedding2[a][i,j] for a in range(5)))
    shapetr=s.simplify(s.trace(eta*(2*A5*(shape-eta*s.trace(eta*shape)))))
    eps=s.symbols('epsilon');Kbg=ep*H*eta+eps*K;Gauss=s.trace(eta*Kbg)**2-s.trace(eta*Kbg*eta*Kbg)
    linearGauss=s.diff(Gauss,eps).subs(eps,0)
    T=s.symbols('Ttrace');trace_equation=s.expand(-6*A5*s.trace(eta*K)+A4*linearGauss-T/2)
    beta=s.simplify(s.diff(trace_equation,v[0])/(-6*A5))
    emit('shape_and_Gauss_variation',{'embedding_normal':normals,'shape_K_change':shape,'shape_junction_trace':shapetr,'Gauss_parent_contraction':Gauss,'linear_Gauss':linearGauss,'boundary_trace_after_Gauss':trace_equation,'beta':beta})
    # Derive the 4D and 5D trace weights from the transverse EH inverse separately.
    weights={}
    for n in [4,5]:
        et=s.diag(1,*([-1]*(n-1)));pv=[1]+[0]*(n-1);pairsn=[(i,j) for i in range(1,n) for j in range(i,n)];vs=s.symbols('v0:'+str(len(pairsn)));hh=s.zeros(n)
        for a,(i,j) in zip(vs,pairsn):hh[i,j]=a;hh[j,i]=a
        ga=[[[et[a,a]*(pv[b]*hh[a,d]+pv[d]*hh[a,b]-pv[a]*hh[b,d])/2 for d in range(n)] for b in range(n)] for a in range(n)]
        ll=sum(et[m,m]*sum(ga[a][m][m]*ga[b][a][b]-ga[a][m][b]*ga[b][m][a] for a in range(n) for b in range(n)) for m in range(n));inv=s.hessian(ll,vs).inv();i=pairsn.index((1,1));j=pairsn.index((2,2));weights[n]=s.simplify(inv[i,j]/(inv[i,i]-inv[i,j]))
    scalar_response=-(weights[5]-weights[4])/A4;Z=s.simplify(-1/(2*scalar_response))
    emit('bending_kinetic_normalization',{'trace_weights':weights,'principal_scalar_etaT_response_times_p2':scalar_response,'Zpi_Minkowski_from_linear_source_coupling':Z,'Zpi_background':s.factor(Z*beta),'source_coupling':'-pi*T/2; pi is the conformal metric contribution; principal high-momentum boundary normalization.'})
    # Conformal Einstein-frame contribution derived from the actual 4D metric.
    d=s.Function('d')(t);F=s.Function('F')(d);F0=s.symbols('F0',positive=True);g=F0/F*eta;_,Rc,_=curvature(g,[t,x,y,z]);Lc=s.simplify((F0/F)**2*F*Rc);pd=s.diff(Lc,s.diff(d,t,2));Lc1=s.simplify(Lc-pd*s.diff(d,t,2)-s.diff(pd,t)*s.diff(d,t));coef=s.simplify(Lc1/s.diff(d,t)**2)
    emit('Einstein_frame_from_parent_curvature',{'metric':g,'R':Rc,'density_FR':Lc,'first_derivative_density':Lc1,'coefficient_dprime_squared':coef,'scope':'At the background F0=F(d0), this produces the 3 F_prime^2/F term in the canonical Z_d, in addition to twice the Jordan kinetic coefficient.'})
    # Actual local curvature invariant variation before integration by parts.
    AA,BB,CC,RR,QQ,SS,vol=s.symbols('A B C R Ricci_squared Riemann_squared volume');f=AA*RR+BB*RR**2+CC*(SS-2*QQ+RR**2/3);L=vol*f
    emit('curvature_parent_variation_coefficients',{'parent':L,'partial_volume':s.diff(L,vol),'partial_R':s.diff(L,RR),'partial_Ricci2':s.diff(L,QQ),'partial_Riemann2':s.diff(L,SS),'identity':'delta R=R_mn delta g^mn-(g_mn Box-nabla_m nabla_n)delta g^mn in the opposite-R convention. The curvature-squared coefficients above are differentiated from the parent before the two integrations by parts.'})
    # Supplement the preflight dimension registry with the explicitly normalized fermion/gauge and radion terms.
    M,Ld,Td,Qd=[s.eye(4)[:,i] for i in range(4)];ed=M-Ld-2*Td;hb=M+2*Ld-Td;cd=Ld-Td;Abar=M+Ld-Qd-Td;muEM=M+Ld-2*Qd
    dims={'Dirac_kinetic':hb+cd-3*Ld-Ld,'Dirac_mass':hb+cd-3*Ld-Ld,'Maxwell':-muEM+2*(Abar-Ld),'scalar_ghost_determinant_normalization':2*(M/2+Ld/2-Td-Ld),'radion_Z_dprime2':ed+2*(Ld-Ld),'radion_trace_coupling':-Ld+Ld+ed,'C2_density':hb+cd-4*Ld,'R2_density':hb+cd-4*Ld}
    emit('supplemental_dimensions',{'basis':['M','L','T','Q'],'Dirac_field_dimension':-3*Ld/2,'rows':{k:{'dimension':v,'target':ed,'residual':v-ed} for k,v in dims.items()},'count':len(dims),'note':'Dirac field normalized as a number-density amplitude with explicit hbar*c; gauge components use Abar=(A0/c,A). Ghost normalization is a determinant representation, not an added propagating physical sector.'})
if __name__=='__main__':main()
