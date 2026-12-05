"""Sharp bilayer cut banks, with all open KK thresholds retained.

The real part is exponentially scaled and has a complete heat-tail bound.
The imaginary part sums every open threshold from the saved high spectrum;
it is never truncated using the heat weight.
"""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights

def main():
    p=argparse.ArgumentParser();p.add_argument('--grid',type=Path,required=True);p.add_argument('--zero',type=Path,required=True);p.add_argument('--mass',default='0');p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=65
    grid=json.loads(a.grid.read_text());zero=json.loads(a.zero.read_text());out={};eps=mp.mpf(grid['scope']['epsilon']);length=2*mp.asinh(mp.sqrt((1+eps)/eps));qa=(mp.pi/length)**2;mass=mp.mpf(a.mass)**2;selected=[(n,sp) for n,sp in populations() if sp[0][2]==a.mass]
    def txt(x):return mp.nstr(x,58)
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def rat(x):return mp.mpf(x.numerator)/x.denominator
    forms={}
    for name,sp in selected:
        aa=F(0);polys=[[F(0)]*3 for _ in range(2)]
        for spin,xi,m,n in sp:
            A,w,r=beta_weights(spin,xi);mult=n*(2 if spin=='Dirac' else 1);aa+=mult*A
            for ch,pv in enumerate([w,r]):polys[ch]=[x+mult*y for x,y in zip(polys[ch],pv)]
            if spin=='Maxwell':
                A,w,r=beta_weights('scalar','0');aa+=n*A
                for ch,pv in enumerate([w,r]):polys[ch]=[x+n*y for x,y in zip(polys[ch],pv)]
        forms[name]=(rat(aa),[[rat(x) for x in row] for row in polys]);emit(name+'_positive_tower',{'A1':str(aa),'beta_polynomials':[[str(x) for x in row] for row in polys]})
    emit('scope',{'epsilon':str(eps),'base_mass_over_kappa':a.mass,'window':'R3-sharp','zero_mode_reused':str(a.zero),'spectra_reused':str(a.grid),'precision_dps':65,'real_KK_counts':[20,40],'imaginary_KK_modes':2048,'refinements':[32768,65536],'real_tail_proof':'For real x != 0, |Re E1(x-i0)| <= exp(-x)*(1+|log|x||). For x>0 split its positive integral at 1; for x=-a use Ei(a)=gamma+log(a)+integral_0^a (exp(t)-1)/t dt and (exp(t)-1)/t<=exp(t). The beta integral of the logarithm is bounded after factoring its quadratic; the saved conservative constant is 6+|log(s/4)|+log(1+4r/s).','heat_tail_proof':'lambda_n >= (pi/L)^2*(n+1)^2-2 gives a complete geometric Gaussian upper bound. This bounds the scaled real part only.','threshold_proof':'The omitted n>2048 thresholds lie above s whenever the global lower bound at n=2049 exceeds s/4. All 2048 stored positive modes are scanned for the imaginary part without an exp(-lambda) factor.','accuracy_scope':'Finite eigenvalues are saved Richardson estimates. Their mesh differences remain separate from the full omitted-mode analytic bounds.'})
    saved={}
    for mesh in [32768,65536]:
        lam=list(map(mp.mpf,grid['Richardson_N'+str(mesh)]['positive_lambda_over_kappa2']));modes=[x+mass for x in lam];eh={N:sum(mp.exp(-r)-r*mp.e1(r) for r in modes[:N]) for N in [20,40]};emit('mesh'+str(mesh)+'_Einstein',{'positive_I1':{str(N):txt(v) for N,v in eh.items()},'omitted_I1_upper':{str(N):txt(mp.exp(-(qa*(N+2)**2-2+mass))/((qa*(N+2)**2-2+mass)*(1-mp.exp(-qa*(2*(N+2)+1))))) for N in [20,40]}})
        qrows=zero[selected[0][0]+'_raw']['rows'];rows={name:[] for name,_ in selected}
        for idx,qrow in enumerate(qrows):
            s=mp.mpf(qrow['s_over_Lambda2']);factor=mp.exp(-s/4);summed=[mp.mpf(0)]*3;values={};quadrature_tail=mp.mpf(0)
            for number,r in enumerate(modes[:40],1):
                scale=mp.sqrt(s)/2 if s>64 else mp.mpf(1);end=scale;cutoff=min(end,mp.mpf(16));nodes={mp.mpf(0),cutoff}
                nodes.update(mp.mpf(x) for x in ['.25','.5','1','2','4','8','12'] if mp.mpf(x)<cutoff)
                if s>4*r:
                    root=scale*mp.sqrt(1-4*r/s)
                    if 0<root<cutoff:nodes.add(root)
                cache={}
                def base(y):
                    if y not in cache:
                        beta=y/scale;x=r-s*(1-beta*beta)/4
                        if x==0:return mp.inf
                        value=mp.e1(x) if x>0 else -mp.ei(-x);cache[y]=factor*value/scale
                    return cache[y]
                for ell in range(3):summed[ell]+=mp.quad(lambda y:(y/scale)**(2*ell)*base(y),sorted(nodes))
                if cutoff<end:quadrature_tail+=mp.exp(-r-cutoff**2)*(6+abs(mp.log(s/4))+mp.log(1+4*r/s))
                if number in [20,40]:values[number]=list(summed)
            imag=[mp.pi*sum((1-4*r/s)**(mp.mpf(2*ell+1)/2) for r in modes if 4*r<s)/(2*ell+1) for ell in range(3)];nextlower=qa*(len(modes)+2)**2-2+mass;closed=4*nextlower>s;tail={}
            for N in [20,40]:
                first=qa*(N+2)**2-2+mass;heat=mp.exp(-first)/(1-mp.exp(-qa*(2*(N+2)+1)));constant=1/(first-s/4) if s<2*first else 6+abs(mp.log(s/4));tail[N]=heat*constant
            emit('mesh'+str(mesh)+'_q'+str(idx)+'_masters',{'s_over_kappa2':txt(s),'real_moments_scaled_by_exp_minus_s4':{str(N):list(map(txt,v)) for N,v in values.items()},'real_omitted_KK_bound_scaled_l0':{str(N):txt(v) for N,v in tail.items()},'real_quadrature_truncation_bound_scaled_l0':txt(quadrature_tail),'imaginary_moments_all_open_thresholds':list(map(txt,imag)),'first_omitted_threshold_lower':txt(4*nextlower),'active_positive_thresholds':sum(4*r<s for r in modes)})
            emit('mesh'+str(mesh)+'_q'+str(idx)+'_threshold_assessment',{'all_open_thresholds_included':closed})
            if not closed:raise ArithmeticError('The saved high spectrum does not contain every open threshold; no spectral density emitted.')
            if not all(mp.isfinite(v) for vv in values.values() for v in vv):raise ArithmeticError('A real cut quadrature is nonfinite; raw operands preserved.')
            for name,_ in selected:
                az,poly=forms[name];zero_row=zero[name+'_raw']['rows'][idx];record={'s_over_kappa2':txt(s),'channels':{}}
                for ch,label in enumerate(['spin2','spin0']):
                    scale_ch=1 if ch==0 else 6;zk=zero_row[label];re0=mp.mpf(zk['K_real_over_hLambda4']);im0=mp.mpf(zk['K_imag_over_hLambda4']);kre={N:factor*(re0+s*az*eh[N]*(mp.mpf('.5') if ch==0 else -1))+scale_ch*s*s*sum(p*v for p,v in zip(poly[ch],values[N])) for N in [20,40]};kim=im0+scale_ch*s*s*sum(p*v for p,v in zip(poly[ch],imag));rho=kim*factor**2/(mp.pi*(kre[40]**2+(kim*factor)**2));record['channels'][label]={'K_real_scaled_by_exp_minus_s4':txt(kre[40]),'K_imag':txt(kim),'rho_times_hkappa4':txt(rho),'continuum_sign':int(mp.sign(rho)),'N40_minus_N20_scaled_real_K':txt(kre[40]-kre[20]),'real_curvature_omitted_bound_scaled':txt(sum(abs(v) for v in poly[ch])*(tail[40]+quadrature_tail))}
                rows[name].append(record);emit('mesh'+str(mesh)+'_'+name+'_q'+str(idx),record)
        for name,_ in selected:
            emit('mesh'+str(mesh)+'_'+name+'_rows',rows[name])
            if mesh==65536:emit(name+'_spectral_refinement',{'rows':[{'s_over_kappa2':r['s_over_kappa2'],'rho_differences':{ch:txt(mp.mpf(r['channels'][ch]['rho_times_hkappa4'])-mp.mpf(old['channels'][ch]['rho_times_hkappa4'])) for ch in ['spin2','spin0']}} for r,old in zip(rows[name],saved[name])]})
            saved[name]=rows[name]
    emit('coverage',{'populations':len(selected),'grid_points':97,'spectral_mesh_pairs':2,'real_KK_doubling':[20,40],'complete_real_tail_bound':True,'all_open_imaginary_thresholds_included':True,'global_pole_census':False,'dispersion_sum_rule':False})

if __name__=='__main__':main()
