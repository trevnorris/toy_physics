#!/usr/bin/env python3
"""Record explicit human/agent observations; never infer review from rendering."""
from common import *
import argparse

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);p.add_argument('--pages',required=True,help='Comma-separated pages actually inspected');p.add_argument('--figures',required=True,help='Comma-separated figure stems actually inspected');p.add_argument('--notes',required=True);a=p.parse_args();root=Path(a.input).resolve();guarded();pages=sorted(set(map(int,a.pages.split(','))));figs=a.figures.split(',');build=read(root/'build/BUILD_RESULT.json')
 if pages!=list(range(1,build['pages']+1)) or sorted(figs)!=sorted(r['name'] for r in read(root/'figures/FIGURE_MANIFEST.json')['figures']):raise RuntimeError('Complete explicit inspection required')
 result={'pdf_sha256':sha(root/'manuscript.pdf'),'scope':'Visual layout inspection of every rendered page and all six individual figures; not scientific independent review.','notes':a.notes,'pages':[{'page':i,'reviewed':True,'render_sha256':sha(root/'_scratch/visual/pages'/('page-'+str(i).zfill(len(str(build['pages'])))+'.png'))} for i in pages],'figures':[{'file':'figures/'+n+'.pdf','sha256':sha(root/'figures'/(n+'.pdf')),'reviewed':True} for n in figs]};write(a.output,result)
if __name__=='__main__':main()
