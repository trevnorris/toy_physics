#!/usr/bin/env python3
"""B1 scalar determinant from the parent metric action, with both normalized u choices.

Euclidean g=I+h. Scalar field chi=(-g_L)^(1/4) phi uses the covariant
configuration-space scalar measure. No frequency contact term is subtracted.
"""
import argparse, hashlib, json, math
from pathlib import Path
import numpy as np
import sympy as s


class Jet:
    """Bivariate metric amplitudes a exp(ipx), b exp(-ipx), exact through ab."""
    def __init__(self,value=0):
        self.d=value if isinstance(value,dict) else {(0,0):s.sympify(value)}
    def __add__(self,other):
        other=other if isinstance(other,Jet) else Jet(other);out=dict(self.d)
        for key,val in other.d.items():out[key]=s.expand(out.get(key,0)+val)
        return Jet({key:val for key,val in out.items() if val!=0})
    __radd__=__add__
    def __neg__(self):return Jet({key:-v for key,v in self.d.items()})
    def __sub__(self,other):return self+-asjet(other)
    def __rsub__(self,other):return asjet(other)+-self
    def __mul__(self,other):
        other=asjet(other);out={}
        for (a,b),v in self.d.items():
            for (c,d),w in other.d.items():
                if a+c>1 or b+d>1:continue
                key=(a+c,b+d);out[key]=out.get(key,0)+v*w
        return Jet({key:s.expand(val) for key,val in out.items() if val!=0})
    __rmul__=__mul__
    def power1(self,power):
        # All geometric factors below have background value one.
        e=self-1
        return 1+power*e+power*(power-1)/2*e*e
    def coef(self,a,b):return self.d.get((a,b),s.Integer(0))


def asjet(value):return value if isinstance(value,Jet) else Jet(value)
def matmul(a,b):return [[sum(a[i][k]*b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
def trace(a):return sum(a[i][i] for i in range(4))


def geometry(A,B,prescription):
    H=[[Jet({(1,0):A[i,j],(0,1):B[i,j]}) for j in range(4)] for i in range(4)]
    HH=matmul(H,H);inv=[[Jet(int(i==j))-H[i][j]+HH[i][j] for j in range(4)] for i in range(4)]
    tr=trace(H);vol=1+tr/2 if False else 1+s.Rational(1,2)*tr+s.Rational(1,8)*tr*tr-s.Rational(1,4)*trace(HH)
    if prescription=='coordinate':
        u=[(1+H[0][0]).power1(-s.Rational(1,2))]+[Jet(0) for _ in range(3)]
    else:
        factor=inv[0][0].power1(-s.Rational(1,2));u=[inv[i][0]*factor for i in range(4)]
    P=[[inv[i][j]-u[i]*u[j] for j in range(4)] for i in range(4)]
    norm=sum((int(i==j)+H[i][j])*u[i]*u[j] for i in range(4) for j in range(4))-1
    return inv,vol,P,norm


def bilinear(A,B,prescription,qin,qout,p,mu,alpha):
    inv,vol,P,norm=geometry(A,B,prescription)
    field=vol.power1(-s.Rational(1,2));invvol=vol.power1(-1)
    def derivative(jet,base,index):
        return Jet({key:s.I*(base[index]+(key[0]-key[1])*p[index])*v for key,v in jet.d.items()})
    def lap(base):
        current=[sum(vol*P[i][j]*derivative(field,base,j) for j in range(4)) for i in range(4)]
        return -invvol*sum(derivative(current[i],base,i) for i in range(4))
    value=vol*(sum(inv[i][j]*derivative(field,qin,i)*derivative(field,qout,j) for i in range(4) for j in range(4))
               +mu**2*field*field+alpha*lap(qin)*lap(qout))
    return value,norm


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--input',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();cfg=json.loads(args.input.read_text())
    nu,qx,qy,qz,w,k=s.symbols('nu qx qy qz omega_E k',real=True)
    q,mu,alpha=s.symbols('q mu alpha_s',positive=True)
    loop=s.Matrix([nu,qx,qy,qz]);p=s.Matrix([w,0,0,k]);zero=s.zeros(4)
    bases={}
    for label,entries in [('00',[(0,0)]),('0z',[(0,3),(3,0)]),('zz',[(3,3)]),('perp',[(1,1),(2,2)]),('TT',[(1,2),(2,1)])]:
        mat=s.zeros(4)
        for i,j in entries:mat[i,j]=1
        bases[label]=mat
    names=['00','0z','zz','perp'];all_names=names+['TT']
    # Free kernel and every perturbation vertex come from the same parent bilinear.
    free,_=bilinear(zero,zero,'normal',loop,-loop,p,mu,alpha);Kparent=s.expand(free.coef(0,0))
    Kplus=Kparent.subs({nu:nu+w,qz:qz+k},simultaneous=True)
    Kw=s.expand(Kplus).coeff(w,1).subs(k,0);Kk=s.expand(Kplus).coeff(k,1).subs(w,0)
    Kww=s.expand(Kplus).coeff(w,2).subs(k,0);Kkk=s.expand(Kplus).coeff(k,2).subs(w,0)
    Kwk=s.expand(Kplus).coeff(w,1).coeff(k,1)
    E2=q*q+mu*mu+alpha*q**4;K0=nu*nu+E2
    def angle_average(poly):
        result=0
        for powers,coefficient in s.Poly(s.expand(poly),qx,qy,qz).terms():
            if any(j%2 for j in powers):continue
            total=sum(powers)
            factor=s.prod(s.factorial2(j-1) if j else 1 for j in powers)/s.factorial2(total+1)
            result+=coefficient*factor*q**total
        return s.expand(result)
    def coeff(poly,a,b):return s.expand(poly).coeff(w,a).coeff(k,b)
    keys={'mass':(0,0),'omega2':(2,0),'omega_k':(1,1),'k2':(0,2)}
    def frequency_split(terms):
        # One common denominator allows divergent pieces to cancel before diagnosis.
        numerator=s.expand(sum(angle_average(value)*K0**(4-power) for power,value in terms.items()))
        contact,remainder=s.div(numerator,s.expand(K0**4),nu)
        contact=s.factor(contact);remainder=s.expand(remainder)
        finite=0
        for (power,),coef in s.Poly(remainder,nu).terms():
            if power%2:continue
            j=power//2
            finite+=coef*E2**s.Rational(2*j-7,2)*s.gamma(j+s.Rational(1,2))*s.gamma(s.Rational(7,2)-j)/(2*s.pi*s.gamma(4))
        finite=s.factor(finite)
        divergent=0;frequency_cut=s.symbols('Nu_cut',positive=True)
        for (power,),coef in s.Poly(contact,nu).terms():
            if power%2==0:divergent+=coef*frequency_cut**(power+1)/(s.pi*(power+1))
        return {'integrand':s.factor(numerator/K0**4),'contact':contact,'finite_remainder_integral':finite,'frequency_cut_divergence':s.factor(divergent)}
    raw={'base_commit':cfg['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'conventions':{'signature':'Euclidean continuation g_E=I+h_E; h_E00=h_L00, h_E0i=i h_L0i, h_Eij=-h_Lij.',
          'measure':'Covariant scalar configuration measure; chi=sqrt(sqrt(g_E))*phi. Fixed coordinate spatial cutoff, full real Euclidean frequency.',
          'normalization':'One real scalar; hbar=c=Lambda=1 numerically. Pi is Hessian of +(1/2) Tr log K. Frequency integrals include 1/(2 pi), radial measure q^2/(2 pi^2).',
          'contact_policy':'A nonzero polynomial in nu makes the full frequency integral undefined. Its coefficient and convergent remainder are recorded separately; no contact subtraction or finite-part assignment to full Pi.',
          'external_order':'All four-by-four entries through O(omega_E^2, omega_E*k, k^2). Exact vertices plus K(q+p) supplied for the unexpanded bubble.'},
         'free_kernel_from_parent':str(Kparent),'basis':{name:str(value) for name,value in bases.items()},'blocks':{},'differences':{}}
    derived={};verts={}
    for prescription in ['coordinate','normal']:
        V={};norms={}
        for name,A in bases.items():
            value,norm=bilinear(A,zero,prescription,loop,-loop-p,p,mu,alpha)
            V[name]=s.expand(value.coef(1,0));norms[name]={str(key):str(s.simplify(val)) for key,val in norm.d.items()}
        verts[prescription]=V;block={};derived[prescription]={}
        pairs=[(a,b) for i,a in enumerate(names) for b in names[i:]]+[('TT','TT')]
        for a,b in pairs:
            value,_=bilinear(bases[a],bases[b],prescription,loop,-loop,p,mu,alpha);tad=s.expand(value.coef(1,1));product=s.expand(V[a]*V[b])
            P00=coeff(product,0,0);P10=coeff(product,1,0);P01=coeff(product,0,1)
            terms={
                'mass':{1:coeff(tad,0,0)/2,2:-P00/2},
                'omega2':{1:coeff(tad,2,0)/2,2:-coeff(product,2,0)/2,3:(P10*Kw+P00*Kww)/2,4:-P00*Kw**2/2},
                'k2':{1:coeff(tad,0,2)/2,2:-coeff(product,0,2)/2,3:(P01*Kk+P00*Kkk)/2,4:-P00*Kk**2/2},
                'omega_k':{1:coeff(tad,1,1)/2,2:-coeff(product,1,1)/2,3:(P10*Kk+P01*Kw+P00*Kwk)/2,4:-P00*Kw*Kk}}
            entries={key:frequency_split(part) for key,part in terms.items()};derived[prescription][a+','+b]=entries
            block[a+','+b]={'cubic_a':str(V[a]),'cubic_b':str(V[b]),'quartic':str(tad),
                'coefficients':{key:{field:str(val) for field,val in obj.items()} for key,obj in entries.items()}}
        raw['blocks'][prescription]={'normalization_residuals':norms,'entries':block}
        args.output.write_text(json.dumps(raw,indent=2)+'\n');print(json.dumps({'symbolic_block_completed':prescription,'entries':block},sort_keys=True),flush=True)
    # Full exact prescription difference, before assigning any finite value to contacts.
    for pair in derived['coordinate']:
        raw['differences'][pair]={}
        for key in keys:
            raw['differences'][pair][key]={field:str(s.factor(derived['coordinate'][pair][key][field]-derived['normal'][pair][key][field]))
                for field in ['integrand','contact','finite_remainder_integral','frequency_cut_divergence']}
    # Linearized scalar gauge vectors generated directly from delta h= p xi + xi p.
    gauge=s.Matrix([[2*w,0],[k,w],[0,2*k],[0,0]])
    gauge_records={}
    for prescription in derived:
        matrices={key:s.zeros(4) for key in keys};contacts={key:s.zeros(4) for key in keys}
        for i,a in enumerate(names):
            for j,b in enumerate(names):
                pair=','.join([a,b] if i<=j else [b,a])
                for key in keys:
                    matrices[key][i,j]=derived[prescription][pair][key]['integrand']
                    contacts[key][i,j]=derived[prescription][pair][key]['contact']
        form=matrices['mass']+w*w*matrices['omega2']+w*k*matrices['omega_k']+k*k*matrices['k2']
        residual=(form*gauge).applyfunc(s.factor)
        gauge_records[prescription]={'gauge_vectors':str(gauge),'integrand_matrices':{key:str(value) for key,value in matrices.items()},
            'gauge_kernel_residual':[[str(val) for val in row] for row in residual.tolist()]}
    raw['gauge']=gauge_records
    args.output.write_text(json.dumps(raw,indent=2)+'\n');print(json.dumps({'differences':raw['differences'],'gauge':raw['gauge']},sort_keys=True),flush=True)
    numerical=[]
    for case in cfg['cases']:
        evaluated=[]
        for nq in cfg['quadrature_orders']:
            nodes,weights=np.polynomial.legendre.leggauss(nq);rq=case['cut']*(nodes+1)/2;rw=weights*case['cut']/2*rq**2/(2*np.pi**2)
            result={}
            for prescription in derived:
                result[prescription]={}
                for pair,entries in derived[prescription].items():
                    result[prescription][pair]={}
                    for key,obj in entries.items():
                        finite_function=s.lambdify((q,mu,alpha),obj['finite_remainder_integral'],'numpy',cse=True)
                        finite=float(np.sum(rw*finite_function(rq,case['mu'],case['alpha'])))
                        contact=obj['contact'].subs({mu:case['mu'],alpha:case['alpha']})
                        divergent_coeff={}
                        for (n,),coefficient in s.Poly(contact,nu).terms():
                            cf=s.lambdify(q,coefficient,'numpy',cse=True)
                            divergent_coeff[str(n)]=float(np.sum(rw*cf(rq)))
                        result[prescription][pair][key]={'full_value':finite if s.simplify(contact)==0 else None,
                            'convergent_remainder':finite,'nu_polynomial_radially_integrated':divergent_coeff}
                tt=result[prescription]['TT,TT'];zt=tt['omega2']['full_value'];zs=tt['k2']['full_value']
                result[prescription]['TT_speed_squared_ratio']=zs/zt if zt is not None and zt!=0 and zs is not None else None
            evaluated.append(result)
        numerical.append({'parameters':case,'coarse':evaluated[0],'refined':evaluated[1]})
    raw['numerical']=numerical
    args.output.write_text(json.dumps(raw,indent=2)+'\n');print(json.dumps({'numerical':numerical},sort_keys=True),flush=True)
    # Direct finite-difference parent check at nonzero external frequency and momentum.
    # Periodic metric a*A*cos(p.x) and fixed chi containing two harmonics.
    fd=[];pnum=s.Matrix([1,0,0,1]);qin=s.Matrix([1,1,0,1]);qsecond=qin+pnum
    modes=[(qin,s.Rational(1,2)),(-qin,s.Rational(1,2)),(qsecond,s.Rational(1,5)),(-qsecond,s.Rational(1,5))]
    ng=12;grid=np.indices((ng,)*4).reshape(4,-1)*(2*np.pi/ng);shape=(ng,)*4
    freqs=np.fft.fftfreq(ng,d=1/ng);wave_arrays=[freqs.reshape(tuple(ng if j==i else 1 for j in range(4))) for i in range(4)]
    def dgrid(field,index):return np.fft.ifftn(1j*wave_arrays[index]*np.fft.fftn(field.reshape(shape))).reshape(-1).real
    chif=np.cos(np.array(qin,dtype=float).ravel()@grid)+.4*np.cos(np.array(qsecond,dtype=float).ravel()@grid)
    profile=np.cos(np.array(pnum,dtype=float).ravel()@grid);identity=np.eye(4)[None,:,:]
    for prescription,name in [('coordinate','TT'),('normal','TT'),('coordinate','0z'),('normal','0z')]:
        A=bases[name];analytic=[s.Integer(0)]*3
        for base1,amp1 in modes:
            for base2,amp2 in modes:
                value,_=bilinear(A,A,prescription,base1,base2,pnum,s.Rational(1,5),s.Integer(1))
                for (a,b),coef in value.d.items():
                    if all(item==0 for item in base1+base2+(a-b)*pnum):analytic[a+b]+=amp1*amp2*coef/(2*2**(a+b))
        analytic=[float(s.simplify(v)) for v in analytic];AA=np.array(A,dtype=float)
        def direct(amplitude):
            gm=identity+amplitude*profile[:,None,None]*AA[None,:,:];gi=np.linalg.inv(gm);vol=np.sqrt(np.linalg.det(gm))
            if prescription=='coordinate':
                uu=np.zeros((len(profile),4));uu[:,0]=1/np.sqrt(gm[:,0,0])
            else:uu=gi[:,:,0]/np.sqrt(gi[:,0,0])[:,None]
            projector=gi-np.einsum('ni,nj->nij',uu,uu);phi=chif/np.sqrt(vol);grad=np.stack([dgrid(phi,i) for i in range(4)],axis=1)
            current=vol[:,None]*np.einsum('nij,nj->ni',projector,grad)
            lap=-sum(dgrid(current[:,i],i) for i in range(4))/vol
            return float(np.mean(vol*(np.einsum('ni,nij,nj->n',grad,gi,grad)+.04*phi**2+lap**2)/2))
        f0=direct(0)
        for step in [.001,.0005]:
            plus=direct(step);minus=direct(-step);values=[f0,(plus-minus)/(2*step),(plus+minus-2*f0)/(2*step*step)]
            fd.append({'prescription':prescription,'metric':name,'step':step,'parent_grid':values,'symbolic_parent_coefficients':analytic,
                       'absolute_residuals':[abs(a-b) for a,b in zip(values,analytic)]})
    raw['finite_difference_vertex_checks']=fd
    args.output.write_text(json.dumps(raw,indent=2)+'\n');print(json.dumps({'finite_difference_vertex_checks':fd,'status':'completed_with_explicit_frequency_contact_classification'},sort_keys=True),flush=True)
    if not all(math.isfinite(x) for row in fd for x in row['parent_grid']):raise RuntimeError('Nonfinite direct vertex check; raw quantities emitted')


if __name__=='__main__':main()
