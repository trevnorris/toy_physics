"""New massive-scalar static responses with previously certified global axis signs.

The continuum spectrum remains an estimate with explicit refinement controls.
Euler summation implements the Abel limit of the spatial Fourier distribution;
it does not move any pole. No Euclidean-pole preparation is included here.
"""
import argparse,json,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations,curvature_moments
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r3_smooth_response import SmoothTower

def main():
    p=argparse.ArgumentParser();p.add_argument('--mass',required=True);p.add_argument('--grid',type=Path,required=True);p.add_argument('--signs',type=Path,required=True);p.add_argument('--rolle',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    mp.mp.dps=60;grid=json.loads(a.grid.read_text());signs=json.loads(a.signs.read_text());rolle=json.loads(a.rolle.read_text());out={};eps=grid['scope']['epsilon'];names=[name for name,sp in populations() if sp[0][2]==a.mass and (name.startswith('Pop-S0_') or name.startswith('Pop-Sxi_xi-1over2_'))];species=dict(populations());ld=np.longdouble;mass2=mp.mpf(a.mass)**2
    if mass2<=0 or not names:raise ValueError('This fresh extension requires a listed strictly positive scalar mass.')
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def strings(x):return np.asarray(x).astype(str).tolist()
    forms={}
    for name in names:
        sg=[]
        for level in ['zero_mode','positive_KK']:
            row=[]
            for ch in ['FW','FR']:
                key=name+'_'+level+'_'+ch;r=signs[key+'_sign'];rr=rolle.get(key+'_assessment',{});row.append(int(r['candidate_sign']) if r['uniform_sign_certificate'] else rr.get('uniform_integrand_sign'))
            sg.append(row)
        emit(name+'_sign_operands',{'zero_and_positive_tower_signs':sg})
        allowed=all(sg[0][ch] in [-1,1] and sg[0][ch]==sg[1][ch] for ch in range(2));emit(name+'_axis_assessment',{'no_nonzero_Euclidean_pole':allowed,'reason':'Strict same-sign integrands for both towers and both channels, integrated against positive proper-time weights.'})
        if not allowed:raise ArithmeticError('Static pilot has no global no-axis-pole certificate.')
        levels=[]
        for positive in [False,True]:
            az=F(0);pw=[F(0)]*3;pr=[F(0)]*3
            for spin,xi,m,n in species[name]:
                aa,w,r=beta_weights(spin,xi);mult=n*(2 if positive and spin=='Dirac' else 1);az+=mult*aa;pw=[x+mult*y for x,y in zip(pw,w)];pr=[x+mult*y for x,y in zip(pr,r)]
                if positive and spin=='Maxwell':
                    aa,w,r=beta_weights('scalar','0');az+=n*aa;pw=[x+n*y for x,y in zip(pw,w)];pr=[x+n*y for x,y in zip(pr,r)]
            levels.append((ld(az.numerator)/az.denominator,np.array([[ld(x.numerator)/x.denominator for x in pw],[ld(x.numerator)/x.denominator for x in pr]])))
        forms[name]=levels
    emit('scope',{'epsilon':eps,'base_mass_over_kappa':a.mass,'window':'R3-smooth','populations':names,'spectrum_source':str(a.grid),'meshes':[32768,65536],'spectral_status':'Saved Richardson estimates, not exact continuum eigenvalues; complete quadratic tail and mesh comparisons retained.','method':'Piecewise Chebyshev representations in log k, independently sampled at degrees 12 and 24; 12/24-point Gauss integration of every half-period; Euler means of orders 32/64/96 with prefixes 16/32. These are numerical convergence controls, not rigorous total-error bounds.','precision':'60 decimal digits for logarithmic zero mode and analytic infinite tail; long-double finite-mode reduction and Fourier arithmetic.','potential_normalization':'P2=2/A-(2/pi) integral sin(kr) F2(k) dk; P0=-1/A-(2/pi) integral sin(kr) F0(k) dk; F2=k/K2(-k^2)+2/(Ak), F0=k/K0(-k^2)-1/(Ak); Phi/(-GM/r)=A*(2P2+P0)/3, Psi/(-GM/r)=A*(P2-P0)/3; sign of A retained.','ultraviolet_prescription':'Euler evaluation of the Abel Fourier limit at r>0. No counterterm, pole deletion, or Yukawa replacement.'})
    kmin=ld('0.000001');kmax=ld(5000);edges=np.linspace(np.log(kmin),np.log(kmax),34,dtype=ld);fourier_nodes={n:tuple(np.asarray(v,dtype=ld) for v in np.polynomial.legendre.leggauss(n)) for n in [12,24]};all_results={}
    for mesh in [32768,65536]:
        tower=SmoothTower(np.array(grid['Richardson_N'+str(mesh)]['positive_lambda_over_kappa2'],dtype=ld),eps);aplus=ld(str(tower.I1(mass2)));As={name:levels[0][0]*ld(str((mass2+2)*mp.log(mass2+2)-2*(mass2+1)*mp.log(mass2+1)+mass2*mp.log(mass2)))+levels[1][0]*aplus for name,levels in forms.items()};emit('mesh'+str(mesh)+'_Einstein',{'positive_tower_I1':str(aplus),'A':{k:str(v) for k,v in As.items()},'tail_I1_bounds':[mp.nstr(mp.re(tower.tail_I1(mass2,'upper')),55),mp.nstr(mp.re(tower.tail_I1(mass2,'lower')),55)]})
        cache={};max_tail_quad=0.0;max_tail_bound=mp.mpf(0)
        def direct(k):
            nonlocal max_tail_quad,max_tail_bound
            q=mp.mpf(str(k))**2;zero=np.array([ld(str(mp.re(v))) for v in curvature_moments('R2b2',a.mass,q)]);positive,err=tower.moments(mass2,-q);positive=np.real(positive).astype(ld);max_tail_quad=max(max_tail_quad,err);bound=tower.tail_error(mass2,q);max_tail_bound=max(max_tail_bound,bound);qnum=ld(str(q));values=[]
            for name,levels in forms.items():
                C,B=levels[0][1]@zero+levels[1][1]@positive;A=As[name];values.append([-2*k*C/(A*(A/2-qnum*C)),-6*k*B/(A*(A+6*qnum*B))])
            return np.array(values,dtype=ld)
        approximants={}
        for degree in [12,24]:
            coeffs=[];nn=degree+1;theta=np.pi*(np.arange(nn,dtype=ld)+ld('.5'))/nn;nodes=np.cos(theta);transform=np.cos(np.arange(nn,dtype=ld)[:,None]*theta[None,:])*ld(2)/nn;transform[0]/=2
            for j,(left,right) in enumerate(zip(edges[:-1],edges[1:])):
                kvals=np.exp((left+right)/2+(right-left)*nodes/2);values=np.array([direct(k) for k in kvals]);coef=np.tensordot(transform,values,axes=(1,0));coeffs.append(coef);emit('mesh'+str(mesh)+'_degree'+str(degree)+'_segment'+str(j),{'logk_interval':strings([left,right]),'sample_k':strings(kvals),'regular_F_samples':strings(values),'coefficients':strings(coef)})
            approximants[degree]=coeffs
        emit('mesh'+str(mesh)+'_tail_controls',{'maximum_tail_quadrature_error_estimate':max_tail_quad,'maximum_complex_curvature_tail_error_bound_l0':mp.nstr(max_tail_bound,50),'scope':'Curvature controls before inversion, not a bound on the final Fourier potential.'})
        for ir in range(17):
            radius=ld(str(mp.power(10,-1+mp.mpf(3)*ir/16)));results={}
            for degree in [12,24]:
                def approx(k):
                    x=np.log(k);j=min(len(edges)-2,max(0,int(np.searchsorted(edges,x)-1)));v=(2*x-edges[j]-edges[j+1])/(edges[j+1]-edges[j]);cs=approximants[degree][j];b1=np.zeros((len(names),2),dtype=ld);b2=b1.copy()
                    for c in reversed(cs[1:]):b0=c+2*v*b1-b2;b2,b1=b1,b0
                    return cs[0]+v*b1-b2
                for order in [12,24]:
                    xn,wn=fourier_nodes[order];pieces=[]
                    for j in range(129):
                        left=max(kmin,ld(j)*ld(str(mp.pi))/radius);right=ld(j+1)*ld(str(mp.pi))/radius;cuts=[left,*[np.exp(e) for e in edges[1:-1] if left<np.exp(e)<right],right];value=np.zeros((len(names),2),dtype=ld)
                        for l,r in zip(cuts[:-1],cuts[1:]):
                            half=(r-l)/2;mid=(r+l)/2
                            for x,w in zip(xn,wn):k=mid+half*x;value+=half*w*np.sin(k*radius)*approx(k)
                        pieces.append(value)
                    partial=np.cumsum(pieces,axis=0);emit('mesh'+str(mesh)+'_r'+str(ir)+'_degree'+str(degree)+'_gauss'+str(order)+'_raw',{'r_kappa':str(radius),'half_period_integrals':strings(pieces),'IR_omission':'0<k<1e-6 is omitted. With F=O(k log k), its contribution is O(r*1e-18*|log(1e-6)|); this is an asymptotic order statement, not a certified error bound.','largest_k':str(ld(129)*ld(str(mp.pi))/radius)})
                    for prefix in [16,32]:
                        for M in [32,64,96]:
                            weights=np.array([ld(math.comb(M,j))/ld(2)**M for j in range(M+1)]);integral=np.tensordot(weights,partial[prefix:prefix+M+1],axes=(0,0));pj=np.array([[2/As[name],-1/As[name]] for name in names])-ld(2)/ld(str(mp.pi))*integral;pot=np.array([[As[name]*(2*v[0]+v[1])/3,As[name]*(v[0]-v[1])/3] for name,v in zip(names,pj)]);key=f'd{degree}_g{order}_N{prefix}_M{M}';results[key]=pot;emit('mesh'+str(mesh)+'_r'+str(ir)+'_'+key,{'r_kappa':str(radius),'Phi_Psi_over_minus_GM_by_r':{name:strings(v) for name,v in zip(names,pot)}})
            best=results['d24_g24_N32_M96'];comparison={'Chebyshev_degree_difference':strings(best-results['d12_g24_N32_M96']),'Gauss_order_difference':strings(best-results['d24_g12_N32_M96']),'Euler_order_difference':strings(best-results['d24_g24_N32_M64']),'Euler_prefix_difference':strings(best-results['d24_g24_N16_M96'])};all_results[mesh,ir]=best
            if mesh==65536:comparison['spectral_mesh_difference']=strings(best-all_results[32768,ir])
            emit('mesh'+str(mesh)+'_r'+str(ir)+'_comparisons',comparison)
    emit('coverage',{'population_count':len(names),'radii':17,'r_range':['0.1','100'],'independent_spectral_mesh_pairs':2,'complete_KK_tail':True,'global_axis_no_zero_certificates_used':True,'rigorous_total_Fourier_error_bound':False})

if __name__=='__main__':main()
