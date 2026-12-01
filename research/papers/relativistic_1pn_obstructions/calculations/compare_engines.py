#!/usr/bin/env python3
"""Cross-engine comparison after emission; no desired physical answer is a criterion."""
import argparse,hashlib,json,re
from pathlib import Path
import sympy as s
from sympy.parsing.mathematica import parse_mathematica

BUILTINS={'Pi','I','E','Sqrt','Sin','Cos','Tan','Exp','Log','Erf','Erfc','Sinh','Cosh','Abs','Derivative','Rational'}
POSITIVE={'gg','rho3','cc','rr','sig','cg','amp','om','kk','qtol'}
def parse_expression(value):
    # Keep ordinary model symbols out of SymPy's function/domain namespace.
    def rename(match):
        word=match.group()
        return word if word in BUILTINS else 'p3var'+word
    expr=parse_mathematica(re.sub(r'\b[A-Za-z][A-Za-z0-9]*\b',rename,value))
    return expr.xreplace({x:s.Symbol(str(x),positive=True) for x in expr.free_symbols
                         if str(x).removeprefix('p3var') in POSITIVE})

def normalize(data):
    rows={r['id']:r for r in data['rows']};notes=[]
    # Mathematica Solve enumerates equal polynomial roots with multiplicity; SymPy roots groups them.
    for case in ['low','tuned','high']:
        ids=sorted([k for k in rows if re.fullmatch('fp.pole_'+case+r'\d+',k)],key=lambda k:int(re.search(r'\d+$',k)[0]))
        if not ids:continue
        groups={}
        for key in ids:
            ix=re.search(r'\d+$',key)[0];value=rows[key]['expression'];groups.setdefault(value,(rows[key],rows['fp.multiplicity_'+case+ix],rows['fp.residue_'+case+ix]))
        for k in list(rows):
            if any(re.fullmatch('fp.'+typ+'_'+case+r'\d+',k) for typ in ['pole','multiplicity','residue']):del rows[k]
        for i,(value,triple) in enumerate(sorted(groups.items(),key=lambda item:float(parse_mathematica(item[0])))):
            for typ,row in zip(['pole','multiplicity','residue'],triple):rows['fp.'+typ+'_'+case+str(i)]={**row,'id':'fp.'+typ+'_'+case+str(i)}
        if len(ids)!=len(groups):notes.append({'case':case,'literal_root_records':len(ids),'unique_poles':len(groups),'operation':'group equal emitted roots; retain each emitted derivative multiplicity and residue'})
    return rows,notes

def classify_record(key, kind, expression):
    """Reporting strata, not tests of the desired physical answer."""
    if key.startswith(('dim.','inherited.')):
        return 'dimensional_component','One exponent of one side/vector; not a separate dimensional identity.'
    shared={'aether.s2','aether.alpha1','aether.alpha2','display.aether_original_alpha2',
            'display.aether_vector_speed','display.aether_scalar_speed','display.slab_soft_scale',
            'display.slab_Cassini_beta_upper','display.J1738_sensitivity_example',
            'display.density_critical_ratio_q1','display.density_critical_ratio_q001',
            'display.shapiro_gamma_GW','display.shapiro_gamma_EM','display.shapiro_difference',
            'display.shapiro_magnitude','laue.trace_boost',
            'laue.energy_boost','tt.polar_kernel','density.Lmed','bounds.alphaY','bounds.effective','bounds.gamma'}
    if key in shared or key.startswith(('kepler.threshold','radiation.phase')) or '.bessel.' in key:
        return 'shared_formula_evaluation','Evaluation of a declared/shared formula; no independent derivation implied.'
    if key=='delaunay.average1' or (key.startswith('fp.hessian.') and expression=='0') or key in {'source.moment_monopole','source.moment_dipole','laue.virial_trace_shift','conformal.null_speed',*(f't1.dust{i}' for i in range(5))}:
        return 'structural_or_convention','Normalization or structural zero, retained for transparent coverage.'
    if kind=='numeric':
        return 'numerical_quadrature','Numerical integral, quadrature ratio, or integral-versus-formula residual.'
    return 'derived_algebra','Symbolic operation on declared inputs; shared author construction evaluated in two engines.'

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input);pairs=[('core',root/'sympy_corrected.json',root/'wolfram_final.json'),('supplement',root/'supplement_sympy_final.json',root/'supplement_wolfram_complete.json')];checks=[];sources={};notes=[]
    pairs.append(('display',root/'display_sympy_final.json',root/'display_wolfram_final.json'))
    for layer,ap,bp in pairs:
        if not ap.exists() or not bp.exists():raise RuntimeError('Missing required engine output')
        aa=json.loads(ap.read_text());bb=json.loads(bp.read_text());am,an=normalize(aa);bm,bn=normalize(bb);notes+=an+bn
        if not aa.get('complete') or not bb.get('complete'):raise RuntimeError('Incomplete engine output')
        for path in [ap,bp]:sources[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
        for key in sorted(set(am)|set(bm)):
            row={'layer':layer,'id':key,'present_in_both':key in am and key in bm}
            if row['present_in_both']:
                av,bv=am[key],bm[key];row.update(sympy=av['expression'],wolfram=bv['expression']); category,reason=classify_record(key,av['kind'],av['expression']);row.update(record_class=category,classification_reason=reason)
                try:
                    if av['kind']=='numeric':
                        clean=lambda z:re.sub(r'([0-9.])(?:e|E)([-+]?\d+)',r'\1e\2',z.strip())
                        x=s.Float(clean(av['expression']),45);y=s.Float(clean(bv['expression']),45);diff=abs(x-y);row.update(absolute_difference=str(diff),agrees=bool(diff< s.Float('1e-25')*(1+abs(x))))
                    else:
                        x=parse_expression(av['expression']);y=parse_expression(bv['expression']);diff=s.simplify(s.expand(x-y));row.update(difference=str(diff),agrees=diff==0)
                except Exception as err:row.update(agrees=False,error=str(err))
            else:row['agrees']=False
            checks.append(row)
    by_layer={layer:sum(r['layer']==layer for r in checks) for layer,_,_ in pairs}
    by_class={key:sum(r.get('record_class')==key for r in checks) for key in sorted({r.get('record_class','missing') for r in checks})}
    result={'authorship':'Author-written paired implementations, not independent scientific review','positive_symbols':sorted(POSITIVE),'sources':sources,'root_normalization':notes,'checks':checks,'counts':{'compared':len(checks),'agree':sum(r['agrees'] for r in checks),'by_layer':by_layer,'by_class':by_class,'derived_and_numerical':sum(by_class.get(k,0) for k in ['derived_algebra','numerical_quadrature'])},'unresolved':[r['id'] for r in checks if not r['agrees']]}
    Path(a.output).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'counts':result['counts'],'unresolved':result['unresolved']}))
    if result['unresolved']:raise SystemExit(1)

if __name__=='__main__':main()
