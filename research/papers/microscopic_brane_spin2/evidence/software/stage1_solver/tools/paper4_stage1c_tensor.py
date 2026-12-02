#!/usr/bin/env python3
"""Parent Hessians, gauge variations, helicity reductions and independent checks."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import sympy as s
from paper4_stage1c_parent import PAIRS,sym,c1,c2,c1_matrix,c2_matrix,schur,parameters

def encode(x):
    if isinstance(x,dict):return {str(k):encode(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [encode(v) for v in x]
    if isinstance(x,s.MatrixBase):return [[str(s.factor(v)) for v in row] for row in x.tolist()]
    if isinstance(x,s.Basic):return str(s.factor(x))
    return x
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit():args.output.write_text(json.dumps(encode(out),indent=2)+'\n');print(json.dumps(encode(out)),flush=True)
    w,k=s.symbols('omega k',real=True,nonzero=True);p1,p2=parameters();axis=s.Matrix([0,0,k])
    H1,L1,_=c1_matrix(axis,w,p1);H2,L2,_=c2_matrix(axis,w,p2)
    out['parents_and_axis_hessians']={'C1_L':L1,'C1_H':H1,'C2_L':L2,'C2_H':H2};emit()
    kv=s.Matrix(s.symbols('kx ky kz',real=True));G1,_,_=c1_matrix(kv,w,p1);G2,_,_=c2_matrix(kv,w,p2)
    g1=s.Matrix([-kv[i]*kv[j] for i,j in PAIRS]+[-s.I*w])
    g2=s.Matrix(10,3,lambda row,col: s.I*((kv[PAIRS[row][0]] if PAIRS[row][1]==col else 0)+(kv[PAIRS[row][1]] if PAIRS[row][0]==col else 0)) if row<6 else (-s.I*w if row-6==col else 0))
    cref=s.symbols('c_ref',positive=True);gt=s.Matrix([0]*6+[-s.I*cref**2*q for q in kv]+[-s.I*w])
    e1=c1(list(g1),kv,w,p1)[1]
    x=s.symbols('xi0:3',real=True);dg=g2*s.Matrix(x);e2=c2(list(dg),kv,w,p2)[1]
    time_kernel=(G2*gt).applyfunc(s.factor)
    out['gauge']={'C1_null':G1*g1,'C1_E_variation':e1['E'],'C1_B_variation':e1['B'],'C1_Ric_variation':e1['Ric'],
       'C2_spatial_null':(G2*g2).applyfunc(s.factor),'C2_K_variation':e2['K'],'C2_Ric_variation':e2['Ric'],
       'C2_time_null':time_kernel,'C2_time_symmetry_solutions':s.solve(list(time_kernel),[p2['lam'],p2['alpha'],cref**2],dict=True),
       'C1_source_variation_after_parts':'kappa_g (d_t rho_src + d_i d_j J_ij) chi',
       'C2_source_variation_after_parts':'-(d_t j_i + d_j T_ij) xi_i',
       'VEH_qualification':'Fourier integrated quadratic action; V_EH2 is invariant up to a divergence, not a pointwise invariant density.'};emit()
    # Helicity bases: T+, Tx, Vx, Vy, transverse trace, longitudinal trace.
    basis=s.Matrix([[1,0,0,0,1,0],[ -1,0,0,0,1,0],[0,0,0,0,0,1],[0,1,0,0,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0]])
    B1=s.diag(basis,s.ones(1));B2=s.diag(basis,s.eye(4))
    h1=(B1.T*H1*B1).applyfunc(s.factor);h2=(B2.T*H2*B2).applyfunc(s.factor)
    r1=schur(h1,[0,1,2,3,4],[6]);r2=schur(h2,[0,1,4],[6,7,8,9])
    def mode(expr):
        return {'kernel':expr,'omega2_coefficient':s.diff(expr,w,2)/2,'omega2':s.solve(expr,w*w)}
    out['helicity']={'basis':basis,'C1_full':h1,'C2_full':h2,'C1_reduced':r1,'C2_reduced':r2,
      'C1_modes':{name:mode(r1[j,j]) for j,name in [(0,'tensor_doublet'),(2,'vector_doublet'),(4,'scalar')]},
      'C2_modes':{name:mode(r2[j,j]) for j,name in [(0,'tensor_doublet'),(2,'scalar')]},
      'C1_scalar_constraint_determinant':h1.extract([4,5,6],[4,5,6]).det(),
      'C2_scalar_determinant_gauge_fixed':h2.extract([4,8,9],[4,8,9]).det()};emit()
    # Independently evaluate Hessians by differentiating the literal numerical parent.
    pv1={p1['rho']:1.3,p1['KB']:0.9,p1['KR']:0.11,p1['Kric']:0.19,p1['lam']:0.14,p1['gam']:0.22}
    pv2={p2['M2']:1.2,p2['c2']:0.8,p2['UV']:1.6,p2['lam']:1.4,p2['alpha']:0.7,p2['b1']:0.13,p2['b2']:0.17}
    sample={w:s.Rational(7,10),kv[0]:s.Rational(2,3),kv[1]:s.Rational(1,3),kv[2]:s.Rational(2,3)}
    numeric=[]
    for name,H,pv,n in [('C1',G1,pv1,7),('C2',G2,pv2,10)]:
        if name=='C1':
            rr=s.symbols('nr0:7',real=True);ii=s.symbols('ni0:7',real=True);v=[a+s.I*b for a,b in zip(rr,ii)];vars=list(rr)+list(ii);L,_=c1(v,kv,w,p1)
        else:
            vars=list(s.symbols('nv0:10',real=True));L,_=c2(vars,kv,w,p2)
        f=s.lambdify(vars,L.subs(sample).subs(pv),'numpy');center=np.linspace(-0.07,0.11,len(vars));target=np.array(s.hessian(L,vars).subs(sample).subs(pv),float)
        for eps in cfg['finite_difference_steps']:
            fd=np.zeros_like(target)
            for i in range(len(vars)):
                for j in range(len(vars)):
                    ei=np.eye(len(vars))[i]*eps;ej=np.eye(len(vars))[j]*eps
                    fd[i,j]=(f(*(center+ei+ej))-f(*(center+ei-ej))-f(*(center-ei+ej))+f(*(center-ei-ej)))/(4*eps*eps)
            numeric.append({'model':name,'step':eps,'max_hessian_error':float(np.max(np.abs(fd-target)))})
    # Rotate the same physical k to the z axis and compare generalized eigenvalues.
    from scipy.linalg import eigvals
    rotation=[]
    khat=np.array([2,1,2],float)/3;ez=np.array([0.,0.,1.]);v=np.cross(ez,khat);V=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
    O=np.eye(3)+V+V@V/(1+ez@khat)
    U=np.zeros((6,6))
    for j in range(6):
        D=np.array(sym(np.eye(6)[j]),float);rot=O@D@O.T
        U[:,j]=[rot[a,b] for a,b in PAIRS]
    for name,H,Haxis,pv in [('C1',G1,H1,pv1),('C2',G2,H2,pv2)]:
        change=np.zeros((H.rows,H.cols));change[:6,:6]=U
        if name=='C1':change[6,6]=1
        else:change[6:9,6:9]=O;change[9,9]=1
        off=np.array(H.subs(sample).subs(pv),complex);on=np.array(Haxis.subs({k:1,w:sample[w]}).subs(pv),complex)
        rotation.append({'model':name,'rotated_H_error':float(np.max(np.abs(change.T@off@change-on)))})
    # Generic off-shell ranks and special parameter loci; no on-shell rank confusion.
    ranks=[]
    base1={p1['rho']:1,p1['KB']:1,p1['KR']:s.Rational(1,5),p1['Kric']:s.Rational(1,7),p1['gam']:s.Rational(1,4),w:s.Rational(7,10),k:1}
    base2={p2['M2']:1,p2['c2']:1,p2['UV']:1,p2['b1']:s.Rational(1,5),p2['b2']:s.Rational(1,7),w:s.Rational(7,10),k:1}
    for le in [0,s.Rational(1,3),1,2]:
        mat=H1.subs(base1).subs(p1['lam'],le);ranks.append({'model':'C1','lambda':le,'nullity':7-mat.rank()})
    for lh,al,bzero in [(2,1,False),(1,1,False),(2,0,False),(1,0,False),(s.Rational(1,3),1,False),(s.Rational(1,3),2,True)]:
        mat=H2.subs({**base2,**({p2['b1']:0,p2['b2']:0} if bzero else {})}).subs({p2['lam']:lh,p2['alpha']:al})
        ranks.append({'model':'C2','lambda':lh,'alpha':al,'beta_zero':bzero,'nullity':10-mat.rank()})
    out['checks']={'finite_differences':numeric,'rotations':rotation,'off_shell_ranks':ranks}
    out['generic_hessians']={'C1':G1,'C2':G2};emit()
    if not all(np.isfinite(row['max_hessian_error']) for row in numeric):raise RuntimeError('Nonfinite Hessian check; raw emitted.')

if __name__=='__main__':main()
