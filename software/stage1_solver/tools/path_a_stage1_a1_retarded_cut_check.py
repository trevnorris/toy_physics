"""Independent residue-plus-cut inversion at points that stress the time solvers."""
import json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_response import Response,rat
mp.mp.dps=70;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');outer=json.loads((d/'r2_outer.json').read_text());model=Response('R2a',dict(populations())['Pop-S0_m0'],outer,'Pop-S0_m0');old=json.loads((d/'retarded_refine_r2a_pop00.json').read_text());out={}
def enc(x):return {'real':mp.nstr(mp.re(x),65),'imag':mp.nstr(mp.im(x),65)}
def val(x):return mp.mpc(x['real'],x['imag'])
def emit(k,v):out[k]=v;(d/'retarded_cut_check.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
emit('scope',{'regulator':'R2a','population':'Pop-S0_m0','identity':'g_cont(t,k)=-2 integral_k^infinity rho(omega^2-k^2) sin(omega*t) d omega for t>0. All pole terms are the same separately cataloged exact residues.','independence':'Direct physical cut transform; neither Bromwich samples nor CQ weights enter the integration. Thresholds and oscillatory half-periods split the finite range; quadosc sums the remaining alternating tail.'})
for ks,index,ts in [('0.01',0,'62.5'),('0.01',1,'125'),('0.1',4,'100'),('0.1',5,'150')]:
 for prec in [35,55]:
  mp.mp.dps=prec;model.cut.cache_clear();k=mp.mpf(ks);t=mp.mpf(ts);thresholds=[mp.sqrt(k*k+4*rat(m)) for m in model.entries];last=int(mp.ceil(t*max(thresholds)/mp.pi));end=last*mp.pi/t;nodes=sorted(set([k,end,*thresholds,*[j*mp.pi/t for j in range(1,last) if j*mp.pi/t>k]]))
  for ch,c in enumerate(['FW','FR']):
   def f(w):
    if w==k:return mp.mpf(0)
    return -2*model.rho(w*w-k*k,ch)*mp.sin(w*t)
   finite,error=mp.quad(f,nodes,error=True,maxdegree=6);tail=mp.quadosc(f,[end,mp.inf],omega=t);answer=finite+tail;previous=old['comparison_k'+ks+'_'+c+'_t'+str(index)];emit('k'+ks+'_'+c+'_t'+str(index)+'_dps'+str(prec),{'t_cLambda':ts,'working_dps':prec,'finite_subintervals':len(nodes)-1,'finite_integral':enc(finite),'finite_error_estimate':mp.nstr(error,20),'oscillatory_tail':enc(tail),'cut_transform':enc(answer),'saved_Bromwich':previous['continuum_Bromwich'],'difference':enc(answer-val(previous['continuum_Bromwich']))})
