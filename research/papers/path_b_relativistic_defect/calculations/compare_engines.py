#!/usr/bin/env python3
"""Recompute acceptance from emitted operands; reject protocol corruptions."""
import sys,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
from decimal import Decimal,localcontext
GROUP_COUNTS={'foundations':39,'geometry':18,'optics':36,'quadrature':25,'saved':31,'gravity':8}
def numeric(v):
 text=re.sub(r'`[0-9.]*','',str(v)).replace('*^','e').replace(' ','')
 with localcontext() as c:
  c.prec=90
  if '/' in text:
   a,b=text.split('/');x=Decimal(a)/Decimal(b)
  else:x=Decimal(text)
 if not x.is_finite():raise ValueError('Nonfinite engine result')
 return x
def compare(a,b,count):
 if len(a)!=count or len(b)!=count or not count:raise ValueError('Missing or extra rows')
 aa={r['id']:r for r in a};bb={r['id']:r for r in b}
 if len(aa)!=count or len(bb)!=count or aa.keys()!=bb.keys():raise ValueError('Duplicate or mismatched IDs')
 result=[]
 for id,x in aa.items():
  y=bb[id]
  if x['category']!=y['category'] or type(x['negative_control']) is not bool or x['negative_control']!=y['negative_control']:raise ValueError('Protocol category/control mismatch')
  cat=x['category'];neg=x['negative_control'];u=numeric(x['value']);v=numeric(y['value'])
  if cat not in ['algebraic','dimensional','structural','mutation','paired_value']:raise ValueError('Unknown category')
  if neg!=(cat=='mutation'):raise ValueError('Control category disagreement')
  equal=abs(u-v)<=Decimal('1e-27')*(1+max(abs(u),abs(v)))
  accept=(u!=0 and v!=0) if neg else ((u==0 and v==0) if cat!='paired_value' else True)
  result.append({'id':id,'category':cat,'negative_control':neg,'sympy':x['value'],'wolfram':y['value'],'ok':bool(equal and accept)})
 return result
def protocol():
 base={'id':'fixture','category':'algebraic','negative_control':False,'value':'0'}
 cases=[('empty',[],[],1),('duplicate',[base,base],[base,base],2),('drop',[base],[base],2),('id',[base],[dict(base,id='other')],1),('category',[base],[dict(base,category='structural')],1),('flag',[base],[dict(base,negative_control=True)],1),('false-positive',[dict(base,value='1')],[dict(base,value='1')],1),('nonfinite',[dict(base,value='NaN')],[base],1),('cross-engine',[dict(base,category='paired_value',value='1')],[dict(base,category='paired_value',value='2')],1),('zero-mutation',[dict(base,category='mutation',negative_control=True)],[dict(base,category='mutation',negative_control=True)],1)]
 result=[]
 for id,a,b,n in cases:
  try:ok=all(r['ok'] for r in compare(a,b,n))
  except (ValueError,ArithmeticError):ok=False
  result.append({'id':id,'rejected':not ok})
 if not all(r['rejected'] for r in result):raise RuntimeError('Comparator accepted corruption')
 return result
def main():
 root,out=cli();guarded();rows=[]
 for name,n in GROUP_COUNTS.items():rows+=compare(read(root/('verify_'+name+'_sympy.json'))['checks'],read(root/('verify_'+name+'_wolfram.json'))['checks'],n)
 if len({r['id'] for r in rows})!=len(rows):raise ValueError('Duplicate IDs across groups')
 import mpmath as mp
 mp.mp.dps=80;closed=[];lookup={r['id']:r for r in rows}
 for S in [16,32,64]:
  for kind in ['endpoint','fixedb']:
   z=mp.sqrt(S*S-1);expected=4*mp.asinh(z)+(-2*z/S if kind=='endpoint' else 2*S/z)
   record=lookup[f'quadrature-{kind}-{S}-c1'];errors={leg:abs(mp.mpf(str(numeric(record[leg])))-expected) for leg in ['sympy','wolfram']}
   closed.append({'id':f'closed-c1-{kind}-{S}','formula':'Eq. (16) endpoint' if kind=='endpoint' else 'fixed conserved b formula following Eq. (16)','expected':mp.nstr(expected,70),'absolute_errors':{k:mp.nstr(v,20) for k,v in errors.items()},'tolerance':'1e-27','ok':all(v<mp.mpf('1e-27') for v in errors.values())})
 result={'scope':'New algebra/analytic RN quadrature only. Cross-engine agreement is not independent empirical evidence. Structural diagnostics are separated from positive residual checks and deliberately invalid inputs. Six additional comparisons test quadrature c1 against the closed forms in Eq. (16) for both engines.','counts':{'total':len(rows),'positive':sum(r['category'] not in ['mutation','structural'] for r in rows),'structural':sum(r['category']=='structural' for r in rows),'negative':sum(r['category']=='mutation' for r in rows)},'group_counts':GROUP_COUNTS,'closed_form_comparisons':closed,'protocol_controls':protocol(),'checks':rows,'unresolved':[r['id'] for r in rows+closed if not r['ok']]};write(out,result)
 if result['unresolved']:raise SystemExit(1)
if __name__=='__main__':main()
