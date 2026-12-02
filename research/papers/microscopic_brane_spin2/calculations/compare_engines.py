#!/usr/bin/env python3
"""Recompute acceptance, require complete pairs, and report disjoint check totals."""
import sys,re
from pathlib import Path
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import cli,read,write,guarded
from decimal import Decimal,getcontext
getcontext().prec=80
EXPECTED_COUNTS={'verify':93,'verify_geometry':85,'verify_quadrature':70,'verify_supplement':86}

def numeric(v):
 text=re.sub(r'`[0-9.]*','',str(v)).replace('*^','E')
 if '/' in text:
  a,b=text.split('/');value=Decimal(a)/Decimal(b)
 else:value=Decimal(text)
 if not value.is_finite():raise ValueError('Nonfinite numeric value')
 return value

def unique(rows,where):
 ids=[r['id'] for r in rows];duplicates=[k for k,v in Counter(ids).items() if v>1]
 if duplicates:raise ValueError('Duplicate check IDs in '+where+': '+str(duplicates))
 return {r['id']:r for r in rows}

def acceptance(row):
 value=numeric(row['value']);kind=row['category'];neg=row['negative_control']
 if type(neg) is not bool:raise ValueError('Nonboolean negative_control')
 if kind not in ['algebraic','dimensional','structural','mutation','quadrature']:raise ValueError('Unknown category')
 if kind=='quadrature':
  if neg:raise ValueError('Quadrature controls require an explicit separate specification')
  ref=numeric(row['reference']);rt=row['relative_tolerance'];at=row['absolute_tolerance']
  if ref:
   if at is not None or rt is None:raise ValueError('Nonzero target needs relative tolerance only')
   tol=numeric(rt);limit=tol*abs(ref)
  else:
   if rt is not None or at is None:raise ValueError('Zero target needs absolute tolerance only')
   tol=numeric(at);limit=tol
  if tol<=0:raise ValueError('Invalid tolerance')
  ok=abs(value-ref)<limit
 else:ok=value!=0 if neg else value==0
 # Reported flags are consistency assertions, never the acceptance criterion.
 if type(row['ok']) is not bool or row['ok']!=ok:raise ValueError('Incorrect reported ok: '+row['id'])
 return bool(ok)

def compare(a,b,where,expected_count=None):
 ar=unique(a,where+' SymPy');br=unique(b,where+' Wolfram')
 required=EXPECTED_COUNTS.get(where) if expected_count is None else expected_count
 if not a or not b:raise ValueError('Empty check pair: '+where)
 if required is None or len(a)!=required or len(b)!=required:raise ValueError('Unexpected per-prefix count: '+where)
 if set(ar)!=set(br):raise ValueError('Unequal check identities: '+str(set(ar)^set(br)))
 checks=[]
 for id,x in ar.items():
  y=br[id]
  if type(x['negative_control']) is not bool or type(y['negative_control']) is not bool or x['negative_control']!=y['negative_control']:raise ValueError('Mismatched negative_control: '+id)
  if x['category']!=y['category']:raise ValueError('Mismatched category: '+id)
  ox,oy=acceptance(x),acceptance(y);nx,ny=numeric(x['value']),numeric(y['value'])
  equal=abs(nx-ny)<Decimal('1e-23')*max(abs(nx),abs(ny))+Decimal('1e-32') if x['category']=='quadrature' else nx==ny
  row={'id':id,'category':x['category'],'sympy':x['value'],'wolfram':y['value'],'ok':bool(ox and oy and equal),'negative_control':x['negative_control']}
  if x['category']=='quadrature':
   for key in ['reference','relative_tolerance','absolute_tolerance']:
    xv=None if x[key] is None else numeric(x[key]);yv=None if y[key] is None else numeric(y[key])
    if xv!=yv:raise ValueError('Mismatched quadrature '+key+': '+id)
    row[key]=None if xv is None else str(xv)
  for key in ['corruption','corrupted_input','original_dimensions','mutated_dimensions','target_dimensions','witness']:
   if x.get(key)!=y.get(key):raise ValueError('Mismatched control definition: '+id+' '+key)
   if key in x:row[key]=x[key]
  if 'full_series_residual' in x or 'full_series_residual' in y:
   row['sympy_full_series_residual']=x['full_series_residual'];row['wolfram_full_series_residual']=y['full_series_residual']
  checks.append(row)
 return checks

def protocol_controls():
 base={'id':'sentinel','category':'algebraic','value':'0','ok':True,'negative_control':False}
 quad=dict(base,category='quadrature',value='1',reference='1',relative_tolerance='2e-10',absolute_tolerance=None)
 zero=dict(quad,value='0',reference='0',relative_tolerance=None,absolute_tolerance='1e-32')
 tests=[('duplicate-SymPy',[base,base],[base],1),('duplicate-Wolfram',[base],[base,base],1),('negative-flag-mismatch',[base],[dict(base,negative_control=True)],1),('category-mismatch',[base],[dict(base,category='structural')],1),('false-positive-algebraic',[dict(base,value='1')],[dict(base,value='1')],1),('false-positive-control',[dict(base,negative_control=True)],[dict(base,negative_control=True)],1),('off-reference-quadrature',[dict(quad,value='1.01')],[dict(quad,value='1.01')],1),('off-zero-quadrature',[dict(zero,value='1e-20')],[dict(zero,value='1e-20')],1),('dropped-pair',[base],[base],2),('empty-pair',[],[],1),('false-negative-flag',[dict(base,ok=False)],[dict(base,ok=False)],1)]
 controls=[]
 for name,a,b,count in tests:
  try:
   rows=compare(a,b,name,count)
   if not all(r['ok'] for r in rows):raise ValueError('Recomputed rejection')
  except ValueError:controls.append({'id':name,'rejected':True})
  else:raise AssertionError('Comparator accepted corruption: '+name)
 try:unique([base,base],'cross-pair duplicate')
 except ValueError:controls.append({'id':'duplicate-across-pairs','rejected':True})
 else:raise AssertionError('Comparator accepted cross-pair duplicate')
 for row in [base,quad,zero,dict(base,value='1',negative_control=True)]:assert compare([row],[row],'valid control',1)[0]['ok']
 return controls

def main():
 root,out=cli();guarded();protocol=protocol_controls();checks=[]
 for prefix in EXPECTED_COUNTS:
  checks+=compare(read(root/(prefix+'_sympy.json'))['checks'],read(root/(prefix+'_wolfram.json'))['checks'],prefix)
 unique(checks,'whole suite')
 positive=[x for x in checks if not x['negative_control'] and x['category']!='structural'];structural=[x for x in checks if not x['negative_control'] and x['category']=='structural'];negative=[x for x in checks if x['negative_control']]
 result={'scope':'Disjoint counts: falsifiable positive finite checks (including dependent and arithmetic consequences), structural diagnostics and physical-input negative controls. Acceptance is recomputed from values and quadrature references/tolerances. Paired implementations are not independent physics proofs.','expected_pair_counts':EXPECTED_COUNTS,'counts':dict(Counter(x['category'] for x in positive)),'all_counts':dict(Counter(x['category'] for x in checks)),'total':len(checks),'falsifiable_positive_checks':len(positive),'structural_checks':len(structural),'negative_controls':len(negative),'negative_control_counts':dict(Counter(x['category'] for x in negative)),'protocol_controls':protocol,'checks':checks,'unresolved':[x['id'] for x in checks if not x['ok']]}
 write(out,result);print(__import__('json').dumps({k:result[k] for k in ['counts','total','falsifiable_positive_checks','structural_checks','negative_controls','unresolved']}))
 if result['unresolved']:raise SystemExit(1)
if __name__=='__main__':main()
