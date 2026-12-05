"""Independent Fourier--Euler Bromwich refinement of the four long-time pilots."""
import json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_response import Response,rat

mp.mp.dps=100
d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
outer=json.loads((d/'r2_outer.json').read_text());cut=json.loads((d/'retarded_cut_tail.json').read_text());catalog=json.loads((d/'r2_labeled_catalogs/r2a_pop00.json').read_text())
model=Response('R2a',dict(populations())['Pop-S0_m0'],outer,'Pop-S0_m0')
def val(x):return mp.mpc(x['real'],x['imag'])
def enc(x):return {'real':mp.nstr(mp.re(x),85),'imag':mp.nstr(mp.im(x),85)}
def emit(k,v):
    out[k]=v;(d/'retarded_fourier_refine.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
poles=[[(val(v['z_over_Lambda2']),val(v['residue_times_hLambda2'])) for v in catalog['R2a_Pop-S0_m0_'+ch+'_physical_catalog']['root_records']] for ch in ['FW','FR']]
R0=[2/model.A,-1/model.A]
emit('scope',{'working_dps':100,'method':'Fourier trapezoidal Bromwich inversion with Euler-accelerated alternating tail; sigma=A/(2t), frequency spacing pi/t, A=64,80.',
              'formula':'g(t)=exp(A/2)/t [Re F(sigma)/2+sum_{n>=1}(-1)^n Re F(sigma+i n pi/t)], up to the explicit exponentially weighted time aliases. Euler levels64/128 and two frequency cut positions are compared.',
              'reuse':'Completed spectral-cut transforms, global physical pole catalog, and origin residue are reused. No prior de Hoog inversion is replayed.',
              'scope_limit':'Observed extraction, Euler and cutoff differences are numerical controls, not interval truncation certificates.'})
for ks,index,ts in [('0.01',0,'62.5'),('0.01',1,'125'),('0.1',4,'100'),('0.1',5,'150')]:
    k=mp.mpf(ks);t=mp.mpf(ts);threshold=int(mp.ceil(t*mp.sqrt(k*k+4*rat(max(model.entries)))/mp.pi));selected=cut['k'+ks+'_t'+str(index)+'_refinement']['selected_cut_values'];results={}
    def transform(p,ch):
        z=-p*p-k*k
        return 1/model.K(z)[ch]-model.contact[ch]-R0[ch]/z-sum(res/(z-root) for root,res in poles[ch])
    for A in [64,80]:
        sigma=mp.mpf(A)/(2*t)
        cache={}
        def term(n,ch):
            if (n,ch) not in cache:cache[n,ch]=mp.re(transform(sigma+1j*mp.pi*n/t,ch))
            return cache[n,ch]
        for offset in [200,400]:
            base=threshold+offset;prefix=[term(0,ch)/2+mp.fsum((-1)**n*term(n,ch) for n in range(1,base+1)) for ch in range(2)]
            operands=[[term(base+1+j,ch) for j in range(128)] for ch in range(2)]
            emit('k'+ks+'_t'+str(index)+'_A'+str(A)+'_offset'+str(offset)+'_operands',{'sigma':mp.nstr(sigma,85),'base_frequency_index':base,'prefix':list(map(enc,prefix)),'alternating_tail_values':[[mp.nstr(v,85) for v in row] for row in operands]})
            for levels in [64,128]:
                answer=[]
                for ch in range(2):
                    row=operands[ch][:levels];tail=mp.mpf(0)
                    for j in range(levels):tail+=row[0]/mp.mpf(2)**(j+1);row=[a-b for a,b in zip(row[:-1],row[1:])]
                    answer.append(mp.exp(mp.mpf(A)/2)/t*(prefix[ch]+(-1)**(base+1)*tail))
                results[A,offset,levels]=answer
                emit('k'+ks+'_t'+str(index)+'_A'+str(A)+'_offset'+str(offset)+'_Euler'+str(levels),{'continuum':list(map(enc,answer)),'minus_saved_spectral_cut':[enc(answer[ch]-val(selected[ch])) for ch in range(2)]})
        model.K.cache_clear()
    emit('k'+ks+'_t'+str(index)+'_comparison',{'extraction_difference':[enc(a-b) for a,b in zip(results[80,400,128],results[64,400,128])],
         'frequency_cut_difference':[enc(a-b) for a,b in zip(results[80,400,128],results[80,200,128])],
         'Euler_level_difference':[enc(a-b) for a,b in zip(results[80,400,128],results[80,400,64])],
         'selected_continuum':list(map(enc,results[80,400,128])),'selected_minus_spectral_cut':[enc(results[80,400,128][ch]-val(selected[ch])) for ch in range(2)]})
emit('coverage',{'stress_times':4,'channels':2,'old_deHoog_jobs_replayed':0})
