#!/usr/bin/env python3
"""Pure-vector conceptual diagrams; no physics result is computed or fitted.

CLI: --input JSON layout specification --output figure directory.
Importable API: render_schematics(input_spec, output_dir) -> manifest dictionary.
The caller should run figure work through the paper's shared guard.
"""
import argparse,hashlib,json,os
from pathlib import Path


def render_schematics(input_spec, output_dir):
    input_spec=Path(input_spec).resolve();output_dir=Path(output_dir).resolve()
    package=Path(__file__).resolve().parent
    os.environ['MPLCONFIGDIR']=str(package/'_scratch/mpl-cache')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch,FancyBboxPatch
    spec=json.loads(input_spec.read_text());output_dir.mkdir(parents=True,exist_ok=True)
    style=spec['style']
    metadata={'Creator':'Paper 2 vector schematic renderer','CreationDate':None,'ModDate':None}
    outputs=[]
    with plt.rc_context({'font.family':'DejaVu Sans','font.size':style['font_size'],'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.8}):
        d=spec['dependencies'];fig,ax=plt.subplots(figsize=d['figsize']);fig.subplots_adjust(left=.012,right=.988,bottom=.02,top=.98);ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
        for box in d['boxes']:
            x,y,w,h=box['rect'];ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.008,rounding_size=0.015',facecolor=box.get('fill',style['slab_top']),edgecolor=style['line'],lw=1.05,zorder=3))
            ax.text(x+w/2,y+h-.048,box['title'],ha='center',va='center',fontsize=10.1,weight='bold',color=style['line'],zorder=4)
            ax.text(x+w/2,y+h*.47,box['body'],ha='center',va='center',fontsize=9,linespacing=1.4,color=style['line'],zorder=4)
            ax.plot([x+.015,x+w-.015],[y+.057,y+.057],color=style['scale_line'],lw=.7,zorder=4)
            ax.text(x+w/2,y+.025,box['scale'],ha='center',va='center',fontsize=8.4,color=style['scale_text'],zorder=4)
        for edge in d['edges']:
            ls='-' if edge['kind']=='mathematical' else (0,(4,3))
            ax.add_patch(FancyArrowPatch(edge['start'],edge['end'],connectionstyle=edge.get('connectionstyle','arc3,rad=0'),arrowstyle='-|>',mutation_scale=12,lw=1.4,linestyle=ls,color=style['line'],zorder=2))
            ax.text(*edge['label_position'],edge['label'],ha=edge.get('ha','center'),va='center',fontsize=8.5,linespacing=1.25,color=style['line'],bbox={'facecolor':'white','edgecolor':'none','pad':1.5},zorder=5)
        for item in d['legend']:
            x,y=item['position'];ls='-' if item['kind']=='mathematical' else (0,(4,3))
            ax.add_patch(FancyArrowPatch((x,y),(x+.065,y),arrowstyle='-|>',mutation_scale=10,lw=1.3,linestyle=ls,color=style['line']))
            ax.text(x+.075,y,item['text'],ha='left',va='center',fontsize=8.4,color=style['line'])
        ax.text(.5,.035,d['footer'],ha='center',va='center',fontsize=8.8,color=style['scale_text'])
        path=output_dir/'model_dependencies.pdf';fig.savefig(path,metadata=metadata);plt.close(fig);outputs.append(path)
    return {'kind':'conceptual vector schematics, not measured or fitted data','input_spec':input_spec.name,'input_sha256':hashlib.sha256(input_spec.read_bytes()).hexdigest(),'renderer':Path(__file__).name,'renderer_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'outputs':[{'path':p.name,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in outputs]}


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    manifest=render_schematics(a.input,a.output)
    (a.output/'SCHEMATIC_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(manifest),flush=True)
if __name__=='__main__':main()
