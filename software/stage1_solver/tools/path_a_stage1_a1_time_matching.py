"""Independent causal CQ comparison at the saved Bromwich sample times."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.fft import ifft
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_response import Response
from path_a_stage1_a1_r2_fast_response import comp
from path_a_stage1_a1_r2_time_evaluator import TimeEvaluator


def main():
 p=argparse.ArgumentParser();p.add_argument('--time',type=Path,required=True);p.add_argument('--outer',type=Path,required=True);p.add_argument('--extended',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=80;old=json.loads(a.time.read_text());scope=old['scope'];model=Response(scope['regulator'],dict(populations())[scope['population']],json.loads(a.outer.read_text()),scope['population']);out={}
 def val(x):return mp.mpc(x['real'],x['imag'])
 def enc(x):return {'real':mp.nstr(mp.re(x),65),'imag':mp.nstr(mp.im(x),65)}
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 origin=[[(int(v['order']),val(v['coefficient'])) for v in row] for row in scope['origin_Laurent_terms']];fast=TimeEvaluator(model,json.loads(a.extended.read_text()),origin);poles=[[(val(v['z_over_Lambda2']),val(v['residue_times_hLambda2'])) for v in old['physical_catalog_'+ch]['root_records']] for ch in ['FW','FR']]
 emit('scope',{'saved_time_source':str(a.time),'regulator':scope['regulator'],'population':scope['population'],'method':'BDF2 convolution quadrature independently evaluated at exactly the saved Bromwich times, with t=T/2 on each new causal grid. Previously completed Laplace inversions are reused unchanged.','precision':'Long-double complex FFT plus arbitrary-precision saved Bromwich values. Grid and radius differences are estimates, not rigorous error bounds.'})
 allrecords=[]
 for ks in ['0.01','0.1','0.5','1','2','5']:
  for index in range(4):
   saved=[]
   for ch in ['FW','FR']:
    prefix='Bromwich_k'+ks+'_'+ch+'_t'+str(index)+'_degree';keys=[key for key in old if key.startswith(prefix)];key=max(keys,key=lambda v:int(v.split('_degree')[-1]));saved.append(old[key])
   t=mp.mpf(saved[0]['t_cLambda']);T=2*t;results={}
   for N,rpower in [(8192,14),(32768,14),(131072,14),(131072,18)]:
    dt=T/N;radius=np.exp(-np.longdouble(rpower)/N);zeta=radius*np.exp(-2j*np.longdouble(str(mp.pi))*np.arange(N//2+1,dtype=np.longdouble)/N);pp=(np.longdouble('1.5')-2*zeta+zeta*zeta/2)/np.longdouble(str(dt));zz=-pp*pp-np.longdouble(ks)**2;values=fast.regular(zz)
    for ch in range(2):
     for root,res in poles[ch]:values[ch]-=comp(res)/(zz-comp(root))
    samples=np.empty((2,N),dtype=np.clongdouble);samples[:,:N//2+1]=values;samples[:,N//2+1:]=np.conjugate(values[:,1:N//2][:,::-1]);coeff=ifft(samples,axis=1);n=N//2;factor=radius**(-n)/np.longdouble(str(dt));answer=[mp.mpc(str(coeff[ch,n].real*factor),str(coeff[ch,n].imag*factor)) for ch in range(2)];results[N,rpower]=answer
    emit('CQ_k'+ks+'_t'+str(index)+'_N'+str(N)+'_radius'+str(rpower),{'t_cLambda':mp.nstr(t,65),'continuum':list(map(enc,answer)),'dt':mp.nstr(dt,65),'N':N,'radius_power':rpower,'dtype':str(samples.dtype)})
   row={'t_cLambda':mp.nstr(t,65),'CQ_minus_Bromwich':[enc(results[131072,14][ch]-val(saved[ch]['continuum'])) for ch in range(2)],'CQ_grid_difference':[enc(results[131072,14][ch]-results[32768,14][ch]) for ch in range(2)],'CQ_radius_difference':[enc(results[131072,14][ch]-results[131072,18][ch]) for ch in range(2)],'saved_Bromwich':saved};emit('comparison_k'+ks+'_t'+str(index),row);allrecords.append(row)
 emit('coverage',{'matched_points':len(allrecords),'channels':2,'negative_time':'The generating series has no negative-index coefficients; the analytic causal-support proof is in the saved time calculation.'})


if __name__=='__main__':main()
