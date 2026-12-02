"""Independent nodal radial Newton solver and canonical spherical dynamics.

Unknowns at r_j=j*h. Scalar exterior is numerical vacuum truncation; the
electrostatic Green function continues to infinity with its full Coulomb tail.
No fixed physical wall or additional term is introduced into the action.
"""
import numpy as np
from scipy.sparse import diags,bmat
from scipy.sparse.linalg import spsolve

def laplacians(N,R):
    h=R/(N+1);r=h*np.arange(1,N+1)
    d2=diags([np.ones(N-1),-2*np.ones(N),np.ones(N-1)],[-1,0,1],format='csc')/h**2
    dn=d2.copy();dn[-1,-1]+=1/h**2
    L=diags(1/r)@d2@diags(r);La=diags(1/r)@dn@diags(r)
    return r,h,d2,L,La

def initial(row,r):
    rr=np.asarray(row['r']);yy=np.asarray(row['y'])
    u=np.interp(r,rr,yy[0],right=1.)
    f=np.interp(r,rr,np.sqrt(yy[2]**2+yy[4]**2),right=0.)
    a=np.interp(r,rr,yy[6]);beyond=r>rr[-1];a[beyond]=yy[6,-1]*rr[-1]/r[beyond]
    return u,f,a

def stationary(row,N=512,R=50.,tol=2e-11):
    r,h,d2,L,La=laplacians(N,R);u,f,a=initial(row,r)
    eta,w=row['eta'],row['wp'];alpha=row['alpha'] if row['kind']=='charged' else 0.
    if not alpha:a[:]=0
    outer=np.zeros(N);outer[-1]=R/(r[-1]*h*h)
    def residual(u,f,a):
        v=w-a
        return np.concatenate([L@u+outer-u*(u*u-1)/(2*eta**2)-2*u*f*f,
            L@f-(u*u-v*v)*f,La@a+2*alpha*v*f*f])
    history=[]
    for iteration in range(35):
        res=residual(u,f,a);norm=float(np.max(np.abs(res)));history.append(norm)
        if norm<tol:break
        v=w-a
        J=bmat([[L-diags((3*u*u-1)/(2*eta**2)+2*f*f),diags(-4*u*f),None],
            [diags(-2*u*f),L-diags(u*u-v*v),diags(-2*v*f)],
            [None,diags(4*alpha*v*f),La-diags(2*alpha*f*f)]],format='csc')
        step=spsolve(J,-res).reshape(3,N)
        factor=1.
        while factor>2**-16:
            trial=[u+factor*step[0],f+factor*step[1],a+factor*step[2]]
            if np.max(np.abs(residual(*trial)))<norm:break
            factor/=2
        u,f,a=trial
    return {'r':r,'h':h,'u':u,'f':f,'a':a,'newton_residual':float(np.max(np.abs(residual(u,f,a)))),
        'newton_history':history,'N':N,'R':R,'eta':eta,'w':w,'alpha':alpha,'kind':row['kind']}

def electrostatic(r,h,rho,alpha):
    """Exact potential of the discrete spherical shells (no outer subtraction)."""
    weighted=h*r*r*rho
    inner=np.cumsum(weighted);outer=np.cumsum((weighted/r)[::-1])[::-1]-weighted/r
    return alpha*(inner/r+outer)

def observables(state):
    r,h,u,f,a=state['r'],state['h'],state['u'],state['f'],state['a'];eta,w,alpha=state['eta'],state['w'],state['alpha']
    v=w-a;Q=4*np.pi*h*np.sum(r*r*2*v*f*f)
    z=np.r_[0,r*(u-1),0];F=np.r_[0,r*f,0]
    G=4*np.pi/h*(np.sum(np.diff(z)**2)/2+np.sum(np.diff(F)**2))
    V=4*np.pi*h*np.sum(r*r*((u*u-1)**2/(8*eta**2)+u*u*f*f))
    K=4*np.pi*h*np.sum(r*r*v*v*f*f)
    Eem=4*np.pi*h*np.sum(r*r*a*v*f*f)
    tail=alpha*Q*Q/(8*np.pi*r[-1])
    return {'Q_hat':float(Q),'E_hat':float(G+V+K+Eem),'I_grad':float(G),'I_pot':float(V),'I_kin':float(K),
        'I_E_full':float(Eem),'I_E_tail':float(tail),'I_E_box':float(Eem-tail),
        'u0_extrapolated':float((4*u[0]-u[1])/3),'f0_extrapolated':float((4*f[0]-f[1])/3),
        'a0_extrapolated':float((4*a[0]-a[1])/3)}
