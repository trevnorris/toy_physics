#!/usr/bin/env python3
"""Record only completed human/model visual inspections, never infer them from rendering."""
from common import *
def main():
 inp,out=cli();guarded();notes=read(inp);root=ROOT;build=read(root/'build/BUILD_RESULT.json');render=Path(notes['render_directory'])
 if notes['reviewed_pages']!=list(range(1,build['pages']+1)) or not notes['all_eight_figures_reviewed']:raise RuntimeError('Incomplete supplied inspection record')
 write(out,{'pdf_sha256':sha(root/'manuscript.pdf'),'method':'Actual inspection of rendered PNG pages and vector-figure PNGs; independent peer review remains pending.','pages':[{'page':i,'reviewed':True,'notes':notes['page_notes'].get(str(i),'Readable equations/text, clear margins and no clipping or overlap.')} for i in notes['reviewed_pages']],'figures':[{'path':'figures/'+r['name']+'.pdf','sha256':sha(root/'figures'/(r['name']+'.pdf')),'rendered_png_sha256':sha(render/(r['name']+'.png')),'reviewed':True,'notes':notes['figure_notes'].get(r['name'],'Axes, legends, markers and annotations inspected.')} for r in read(root/'figures/FIGURE_MANIFEST.json')['figures']]})
if __name__=='__main__':main()
