"""Consequences of saved sharp-family poles for ordinary spectral closure."""
import json
from pathlib import Path
import sympy as s
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):
    out[k]=v;(D/'sharp_spectral_obstruction.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
z,z0,c,d=s.symbols('z z0 c d',nonzero=True)
res=s.residue(1/(c*(z-z0)+d*(z-z0)**2),z,z0)
emit('simple_pole_raw',{'inverse_local_residue':str(res),'residue_identity':str(s.simplify(res-1/c))})
emit('analytic_argument',{
    'ordinary_Kallen_Lehmann':'A convergent spectral integral supported on the real timelike axis, with the stated massless/real-pole terms and any finite contact polynomial, is holomorphic off that support and those real poles. This follows by compact-uniform convergence of the defining dispersion integral; a finite number of subtractions does not create isolated nonreal singularities.',
    'observed_incompatibility':'The preserved full-kernel Rouche certificates establish simple nonreal physical-sheet poles for every listed sharp-window channel. Their inverse-kernel residues are nonzero. Therefore the ordinary real-support Kallen-Lehmann representation cannot equal these inverse kernels. A real-axis spectral-density grid alone cannot close the propagator.',
    'sum_rules':'A sum rule derived from the ordinary real-support representation is inapplicable as a closure identity for these channels. A generalized contour relation would also require all nonreal residues and control at complex infinity. No convergence prescription for an infinite Mittag-Leffler sum is selected here.',
    'retarded_consequence':'The same saved families have unbounded positive Im(omega) at every fixed real k. No ordinary Bromwich line lies to the right of all poles; a causal inverse of finite exponential order cannot be defined by that prescription.',
    'scope':'This is an analytic obstruction, not a replacement numerical impulse response or an assigned gate verdict. The already computed lateral densities and admissible positive-radius static transforms remain separate observables.',
    'contact':'For a static transform at r>0, an exactly determined constant in momentum space contributes only a delta distribution at r=0. Removing that term from the oscillatory integral and retaining its stated contact interpretation changes no coupling or kernel.'})
families=json.loads((D/'sharp_all_domains.json').read_text())
catalog=[]
for key,row in families.items():
    if not key.endswith('_assessment') or 'uniform_family_established' not in row:continue
    base=key[:-len('_assessment')];bounds=families[base+'_uniform_bounds']
    emit(base+'_raw',{'saved_assessment':row,'saved_margin':bounds['margin'],'saved_n_min':bounds['n_min_sufficient'],'source':'sharp_all_domains.json'})
    record={'channel_preparation':base,'ordinary_real_support_spectral_closure':'obstructed' if row['uniform_family_established'] else 'unresolved',
            'ordinary_finite_exponential_order_retarded_inverse':'obstructed' if row['uniform_family_established'] else 'unresolved',
            'witness':'One simple nonreal physical-sheet pole per saved high-index Rouche disk; unbounded Im sqrt(z_n+k^2).','source_key':base+'_uniform_bounds'}
    emit(base+'_consequence',record);catalog.append(record)
emit('catalog',catalog)
emit('coverage',{'sharp_channels':len(catalog),'ordinary_spectral_obstructions':sum(r['ordinary_real_support_spectral_closure']=='obstructed' for r in catalog),'R3_smooth_covered':False,'finite_global_pole_catalog_complete':False})
