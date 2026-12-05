"""Refine only the unsettled tails of the completed independent cut transform."""
import json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_response import Response,numeric,rat

mp.mp.dps=85
d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
outer=json.loads((d/'r2_outer.json').read_text());extended=json.loads((d/'exterior_extended.json').read_text())
old=json.loads((d/'retarded_cut_check.json').read_text());model=Response('R2a',dict(populations())['Pop-S0_m0'],outer,'Pop-S0_m0')
series=[[(r['power'],numeric(r['constant']),numeric(r['log_minus_z'])) for r in extended['R2a_Pop-S0_m0_'+ch+'_physical']['series_coefficients']] for ch in ['FW','FR']]
def enc(x):return {'real':mp.nstr(mp.re(x),75),'imag':mp.nstr(mp.im(x),75)}
def val(x):return mp.mpc(x['real'],x['imag'])
def emit(k,v):
    out[k]=v;(d/'retarded_cut_tail.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
emit('scope',{'source':'retarded_cut_check.json','regulator':'R2a','population':'Pop-S0_m0','working_dps':85,
              'reuse':'The completed 55-digit finite integral through the last PV threshold is copied unchanged. Only its previously unsettled oscillatory tail is refined.',
              'finite_extension':'Half-period Gauss-Legendre integration up to the first sine zero above omega=16, at orders 24 and 48.',
              'infinite_extension':'Euler transformation of alternating half-period integrals, at 32/64/96 levels. The 26-term convergent exact kernel series is used only beyond omega=16; its comparison operands against direct logarithms are emitted.',
              'accuracy':'Observed Gaussian-order and Euler-level differences, with the analytic exterior-series truncation kept distinct. No exact-zero accuracy assertion.'})
quadrature={n:mp.gauss_quadrature(n,'legendre') for n in [24,48]}
for ks,index,ts in [('0.01',0,'62.5'),('0.01',1,'125'),('0.1',4,'100'),('0.1',5,'150')]:
    k=mp.mpf(ks);t=mp.mpf(ts);h=mp.pi/t
    last=int(mp.ceil(max(mp.sqrt(k*k+4*rat(m)) for m in model.entries)/h));start=last*h
    endindex=int(mp.ceil(16/h));end=endindex*h
    def uv_rho(w,ch):
        s=w*w-k*k;log=mp.log(s)-1j*mp.pi
        kernel=sum(s**p*(a+b*log) for p,a,b in series[ch])
        return -mp.im(1/kernel)/mp.pi
    for multiplier in [1,2,4]:
        w=end*multiplier;s=w*w-k*k;direct=model.cut(s)
        emit('k'+ks+'_t'+str(index)+'_UV'+str(multiplier),{'omega':mp.nstr(w,75),'density_series_minus_direct':[enc(uv_rho(w,ch)+mp.im(1/direct[ch])/mp.pi) for ch in range(2)]})
    values={}
    for order in [24,48]:
        x,w=quadrature[order];prefix=[mp.mpf(0),mp.mpf(0)]
        for n in range(last,endindex):
            center=(n+mp.mpf('.5'))*h
            for j in range(order):
                omega=center+h*x[j]/2;factor=-h*w[j]*mp.sin(omega*t)
                cut=model.cut(omega*omega-k*k)
                for ch in range(2):prefix[ch]+=factor*(-mp.im(1/cut[ch])/mp.pi)
        emit('k'+ks+'_t'+str(index)+'_order'+str(order)+'_finite_extension',{'start_omega':mp.nstr(start,75),'end_omega':mp.nstr(end,75),'values':list(map(enc,prefix))})
        halfperiod=[[],[]]
        for n in range(96):
            center=end+(n+mp.mpf('.5'))*h;integral=[mp.mpf(0),mp.mpf(0)]
            for j in range(order):
                omega=center+h*x[j]/2;factor=-h*w[j]*mp.sin((1+x[j])*mp.pi/2)
                for ch in range(2):integral[ch]+=factor*uv_rho(omega,ch)
            for ch in range(2):halfperiod[ch].append(integral[ch])
        emit('k'+ks+'_t'+str(index)+'_order'+str(order)+'_halfperiod_operands',[[mp.nstr(v,75) for v in row] for row in halfperiod])
        for levels in [32,64,96]:
            tails=[]
            for ch in range(2):
                differences=halfperiod[ch][:levels];tail=mp.mpf(0)
                for n in range(levels):
                    tail+=differences[0]/mp.mpf(2)**(n+1)
                    differences=[a-b for a,b in zip(differences[:-1],differences[1:])]
                tails.append((-1)**endindex*tail)
            results=[]
            for ch,channel in enumerate(['FW','FR']):
                previous=old['k'+ks+'_'+channel+'_t'+str(index)+'_dps55'];saved=val(previous['finite_integral']);answer=saved+prefix[ch]+tails[ch]
                results.append(answer)
                emit('k'+ks+'_'+channel+'_t'+str(index)+'_order'+str(order)+'_Euler'+str(levels),{'reused_finite_integral':previous['finite_integral'],'finite_tail_extension':enc(prefix[ch]),'infinite_Euler_tail':enc(tails[ch]),'cut_transform':enc(answer),'difference_from_saved_Bromwich':enc(answer-val(previous['saved_Bromwich']))})
            values[order,levels]=results
        model.cut.cache_clear()
    emit('k'+ks+'_t'+str(index)+'_refinement',{'Gaussian_order_difference':[enc(a-b) for a,b in zip(values[48,96],values[24,96])],
         'Euler_level_difference':[enc(a-b) for a,b in zip(values[48,96],values[48,64])],
         'selected_cut_values':list(map(enc,values[48,96]))})
emit('coverage',{'stress_times':4,'channels':2,'completed_finite_integrals_replayed':0})
