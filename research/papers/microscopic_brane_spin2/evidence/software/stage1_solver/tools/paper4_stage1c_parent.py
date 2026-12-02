"""Fixed C1/C2 Fourier parents. No target spectra or reduced actions supplied."""
import sympy as s

PAIRS=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
def sym(v):
    out=s.zeros(3)
    for value,(i,j) in zip(v,PAIRS):out[i,j]=out[j,i]=value
    return out
def dot(A,B):return sum(A[i,j]*B[i,j] for i in range(A.rows) for j in range(A.cols))
def ric(H,k):
    return (k.dot(k)*H-k*(H*k).T-(H*k)*k.T+k*k.T*s.trace(H))/2
def curl(H,k):return s.Matrix(3,3,lambda i,j:sum(s.LeviCivita(i,l,m)*s.I*k[l]*H[m,j] for l in range(3) for m in range(3)))
def c1(v,k,w,p):
    A=sym(v[:6]);phi=v[6]
    E=-s.I*w*A+k*k.T*phi;B=curl(A,k);R=ric(A,k)
    L=p['rho']/2*(dot(s.conjugate(E),E)-p['lam']*s.conjugate(s.trace(E))*s.trace(E))
    L-=p['KB']/2*(dot(s.conjugate(B),B)+p['gam']*dot(s.conjugate(B),B.T))
    L-=p['KR']/2*s.conjugate(s.trace(R))*s.trace(R)+p['Kric']/2*dot(s.conjugate(R),R)
    return s.expand_complex(L).expand(),dict(E=E,B=B,Ric=R,R=s.trace(R))
def c1_matrix(k,w,p):
    # Real/imaginary independent Fourier amplitudes prevent dropping i-odd mixing.
    re=s.symbols('ar0:7',real=True);im=s.symbols('ai0:7',real=True)
    v=[a+s.I*b for a,b in zip(re,im)];L,blocks=c1(v,k,w,p)
    Hr=s.hessian(L,re);Hi=s.Matrix(7,7,lambda i,j:s.diff(L,re[i],im[j]))
    return (Hr-s.I*Hi).applyfunc(s.simplify), L, blocks
def c2(v,k,w,p):
    h=sym(v[:6]);N=s.Matrix(v[6:9]);n=v[9]
    K=(w*h+k*N.T+N*k.T)/2 # actual K=-i times this; K* K supplies this real form
    R=ric(h,k);tr=s.trace(h);hk=h*k
    V=(k.dot(k)*dot(h,h)-2*hk.dot(hk)+2*tr*k.dot(hk)-k.dot(k)*tr**2)/4
    L=p['M2']*(dot(K,K)-p['lam']*s.trace(K)**2-p['c2']**2*V
        +p['c2']**2*(n*s.trace(R)+p['alpha']*k.dot(k)*n*n)
        -p['c2']**2/p['UV']**2*(p['b1']*s.trace(R)**2+p['b2']*dot(R,R)))
    return s.expand(L),dict(K=K,Ric=R,R=s.trace(R),V=V)
def c2_matrix(k,w,p):
    v=s.symbols('h0:10',real=True);L,blocks=c2(v,k,w,p)
    return s.hessian(L,v),L,blocks
def schur(H,keep,elim):
    return (H.extract(keep,keep)-H.extract(keep,elim)*H.extract(elim,elim).inv()*H.extract(elim,keep)).applyfunc(s.factor)
def parameters():
    rho,KB,KR,Kric,M2,c2,UV=s.symbols('rho_E K_B K_R K_Ric M_eff2 c_2 Lambda_HL',positive=True)
    le,ga,lh,al,b1,b2=s.symbols('lambda_E gamma_B lambda_HL alpha_HL beta_1 beta_2',real=True)
    return dict(rho=rho,KB=KB,KR=KR,Kric=Kric,lam=le,gam=ga),dict(M2=M2,c2=c2,UV=UV,lam=lh,alpha=al,b1=b1,b2=b2)
