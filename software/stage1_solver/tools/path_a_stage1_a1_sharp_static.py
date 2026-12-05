"""Direct spatial Fourier potentials for sharp preparations without axis poles."""
import argparse,json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations,curvature_moments
from path_a_stage1_a1_sharp_euclidean import SharpEuclidean


def main():
 p=argparse.ArgumentParser();p.add_argument('--population',required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=80;out={};model=SharpEuclidean(dict(populations())[a.population]);K=mp.mpf(32)
 def enc(x):return mp.nstr(x,70)
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 emit('scope',{'regulator':'R1','population':a.population,'A_over_hLambda2':enc(model.A),'definition':'Pj(r)=-2/pi integral_0^infinity dk k sin(kr) [1/Kj(-k^2)-Gjinfinity]. Phi/(-G M/r)=A(2P2+P0)/3; Psi/(-G M/r)=A(P2-P0)/3. G=c^4/(16 pi A), retaining its sign.','contact':'The fixed UV constant is a delta distribution at r=0 and contributes nothing at the strictly positive radii requested. It is not a counterterm.','IR_subtraction':'The known simple massless pole is integrated analytically and restored. No pole is removed or moved.','UV_method':'Asymptotic inverse-kernel coefficients integrated from k=32 to infinity using the exact incomplete-gamma sine integrals. The transition operands and last retained tail terms are emitted.','working_dps':80,'quadrature':'24/48-point arbitrary-precision Gauss-Legendre on intervals split at oscillatory half-periods and fixed scales; direct tanh-sinh only on [0,0.01].','scope_limit':'Use only together with the independent Euclidean no-zero certificate. Grid noncrossing alone is insufficient.'})
 emit('UV_operands',{'K_coefficients_in_q':[list(map(enc,row)) for row in model.Kcoeff],'inverse_coefficients_in_q_inverse':[{str(k):enc(v) for k,v in row.items()} for row in model.Gcoeff],'constant_contact':list(map(enc,model.contact)),'simple_origin_residues':list(map(enc,model.R0))})
 actual=model.kernels(K*K)
 emit('UV_transition',{'q':enc(K*K),'direct_kernel':list(map(enc,actual)),'asymptotic_kernel':[enc(sum(c*(K*K)**(1-n) for n,c in enumerate(row))) for row in model.Kcoeff],'inverse_difference':[enc(sum(c/(K*K)**n for n,c in row.items())-1/actual[ch]) for ch,row in enumerate(model.Gcoeff)]})
 quadrature={n:mp.gauss_quadrature(n,'legendre') for n in [24,48]}
 for index in range(17):
  r=mp.power(10,-1+mp.mpf(3)*index/16);nodes=sorted({mp.mpf('.01'),mp.mpf('.1'),mp.mpf('.5'),mp.mpf(1),mp.mpf(2),mp.mpf(4),mp.mpf(8),mp.mpf(16),K,*[j*mp.pi/r for j in range(1,int(mp.floor(K*r/mp.pi))+1) if j*mp.pi/r>mp.mpf('.01')]});small=[mp.quad(lambda k:model.regular_integrand(k)[ch]*mp.sin(k*r),[0,mp.mpf('.001'),mp.mpf('.01')]) for ch in range(2)];tails=[];lastterms=[]
  for ch in range(2):
   terms=[]
   for n,c in model.Gcoeff[ch].items():
    if n<=0:continue
    coefficient=c+(model.R0[ch] if n==1 else 0);integral=mp.im((-1j*r)**(2*n-2)*mp.gammainc(2-2*n,-1j*r*K));terms.append(coefficient*integral)
   tails.append(sum(terms));lastterms.append(terms[-1])
  emit('r'+str(index)+'_analytic_parts',{'rLambda':enc(r),'IR_small_interval':list(map(enc,small)),'UV_tail':list(map(enc,tails)),'last_UV_tail_term':list(map(enc,lastterms)),'finite_intervals':len(nodes)-1})
  results={}
  for order in [24,48]:
   x,w=quadrature[order];integrals=list(small)
   for left,right in zip(nodes[:-1],nodes[1:]):
    center=(left+right)/2;half=(right-left)/2
    for j in range(order):
     k=center+half*x[j];values=model.regular_integrand(k);factor=half*w[j]*mp.sin(k*r)
     for ch in range(2):integrals[ch]+=factor*values[ch]
   pj=[model.R0[ch]-2*(integrals[ch]+tails[ch])/mp.pi for ch in range(2)];phi=model.A*(2*pj[0]+pj[1])/3;psi=model.A*(pj[0]-pj[1])/3;results[order]=[phi,psi];emit('r'+str(index)+'_order'+str(order),{'rLambda':enc(r),'P2_P0':list(map(enc,pj)),'Phi_over_minus_GM_by_r':enc(phi),'Psi_over_minus_GM_by_r':enc(psi)})
  emit('r'+str(index)+'_comparison',{'quadrature_order_difference':[enc(x-y) for x,y in zip(results[48],results[24])],'UV_last_term':list(map(enc,lastterms))})
 emit('coverage',{'r_values':17,'r_range':['0.1','100'],'potentials':2})


if __name__=='__main__':main()
