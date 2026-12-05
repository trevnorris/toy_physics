"""Continue one unfinished radius of the preserved 17-point static grid.

Only missing quadrature orders are evaluated. Clear mpmath's numerical node
cache after each outer panel; this changes storage, not integrands or orders.
"""
import argparse,json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations,curvature_moments
from path_a_stage1_a1_sharp_euclidean import SharpEuclidean
p=argparse.ArgumentParser();p.add_argument('--index',type=int,required=True);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=80
old=json.loads(a.input.read_text());index=a.index;prefix=f'r{index}_';out={k:v for k,v in old.items() if k.startswith(prefix)};journal=a.output.with_suffix('.raw.jsonl').open('x')
def enc(x):return mp.nstr(x,70)
def emit(k,v):
 out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True);a.output.write_text(json.dumps(out,indent=2)+'\n')
emit('scope',{'original':str(a.input),'original_population':old['scope']['population'],'radius_index':index,'original_grid_indices':[0,16],'reused_keys':list(out),'new_grid_points':0,'method':'Same 80-digit integrand, UV tail, 24/48-point Gauss rules and half-period panels as the preserved run; only cache storage is cleared panel by panel. No completed order is replayed.','original_failure':'MemoryError in accumulated numerical quadrature storage; original source/output/logs preserved.'})
if index<10 or index>16:raise ValueError('Outside the explicitly unfinished grid.')
model=SharpEuclidean(dict(populations())[old['scope']['population']]);K=mp.mpf(32);r=mp.power(10,-1+mp.mpf(3)*index/16)
nodes=sorted({mp.mpf('.01'),mp.mpf('.1'),mp.mpf('.5'),mp.mpf(1),mp.mpf(2),mp.mpf(4),mp.mpf(8),mp.mpf(16),K,*[j*mp.pi/r for j in range(1,int(mp.floor(K*r/mp.pi))+1) if j*mp.pi/r>mp.mpf('.01')]})
if prefix+'analytic_parts' in out:
 row=out[prefix+'analytic_parts'];small=list(map(mp.mpf,row['IR_small_interval']));tails=list(map(mp.mpf,row['UV_tail']));lastterms=list(map(mp.mpf,row['last_UV_tail_term']))
else:
 small=[mp.quad(lambda k:model.regular_integrand(k)[ch]*mp.sin(k*r),[0,mp.mpf('.001'),mp.mpf('.01')]) for ch in range(2)];tails=[];lastterms=[]
 for ch in range(2):
  terms=[]
  for n,c in model.Gcoeff[ch].items():
   if n<=0:continue
   coefficient=c+(model.R0[ch] if n==1 else 0);integral=mp.im((-1j*r)**(2*n-2)*mp.gammainc(2-2*n,-1j*r*K));terms.append(coefficient*integral)
  tails.append(sum(terms));lastterms.append(terms[-1])
 emit(prefix+'analytic_parts',{'rLambda':enc(r),'IR_small_interval':list(map(enc,small)),'UV_tail':list(map(enc,tails)),'last_UV_tail_term':list(map(enc,lastterms)),'finite_intervals':len(nodes)-1})
for order in [24,48]:
 key=prefix+'order'+str(order)
 if key in out:continue
 x,w=mp.gauss_quadrature(order,'legendre');integrals=list(small)
 for panel,(left,right) in enumerate(zip(nodes[:-1],nodes[1:])):
  center=(left+right)/2;half=(right-left)/2
  for j in range(order):
   k=center+half*x[j];values=model.regular_integrand(k);factor=half*w[j]*mp.sin(k*r)
   for ch in range(2):integrals[ch]+=factor*values[ch]
  mp.mp._tanh_sinh.clear();mp.mp._gauss_legendre.clear();curvature_moments.cache_clear()
  if panel%25==0:emit(f'{key}_panel{panel}_raw',{'completed_panel':panel,'panels':len(nodes)-1,'partial_integrals':list(map(enc,integrals))})
 pj=[model.R0[ch]-2*(integrals[ch]+tails[ch])/mp.pi for ch in range(2)];phi=model.A*(2*pj[0]+pj[1])/3;psi=model.A*(pj[0]-pj[1])/3
 emit(key,{'rLambda':enc(r),'P2_P0':list(map(enc,pj)),'Phi_over_minus_GM_by_r':enc(phi),'Psi_over_minus_GM_by_r':enc(psi)})
emit(prefix+'comparison',{'quadrature_order_difference':[enc(mp.mpf(out[prefix+'order48'][key])-mp.mpf(out[prefix+'order24'][key])) for key in ['Phi_over_minus_GM_by_r','Psi_over_minus_GM_by_r']],'UV_last_term':list(map(enc,lastterms))})
emit('coverage',{'completed_radius_index':index,'original_grid_only':True,'numerical_cache_clearing':True,'completed_orders_replayed':0});journal.close()
