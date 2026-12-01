#!/usr/bin/env python3
"""Publication vectors from completed Pass 4 optical outputs only.

No solver imports, eigensolves, roots, evolution or fits. Raw selected JSON
tokens are emitted before numeric validity checks; plotting requires complete
inputs. Invoked by the main renderer or directly under the shared guard.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path


def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def render_option_b_figures(root,output_dir):
    root=Path(root).resolve();out=Path(output_dir).resolve();out.mkdir(parents=True,exist_ok=True)
    os.environ['MPLCONFIGDIR']=str(root/'_scratch/mpl-cache')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import numpy as np
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelsize':11,'axes.titlesize':11,'legend.fontsize':9,'pdf.fonttype':42,'ps.fonttype':42,'savefig.bbox':'tight'})
    paths={'cusp':'calculations/option_b/pass5/optics/cusp_results.json','modal':'calculations/option_b/pass4/optics/results/modal_uniform_results.json',
           'binary_modal':'calculations/option_b/pass4/optics/results/binary_modal_results.json',
           'summary':'calculations/option_b/pass4/optics/results/summary_results.json',
           'profiles':'calculations/option_b/pass4/optics/results/modal_profile_summary.json',
           'binary_profiles':'calculations/option_b/pass4/optics/results/binary_profile_summary.json',
           'prior':'calculations/option_b/optics/summary_results.json'}
    inputs={'render_option_b_figures.py':sha(__file__)};cache={};records=[];derived=[];outputs=[];annotations=[]
    for name,path in paths.items():
        inputs[path]=sha(root/path);cache[name]=json.loads((root/path).read_text(),parse_float=str,parse_int=str)
    for name in ['modal','binary_modal','summary','profiles','binary_profiles','cusp']:
        print(json.dumps({'source':paths[name],'completion_status':cache[name].get('status')}),flush=True)
        if cache[name].get('status')!='completed':raise ValueError('Incomplete optical figure source: '+name)
    if cache['profiles']['input_sha256']!=inputs[paths['modal']]:raise ValueError('Profile reduction refers to a changed modal output')
    if cache['binary_profiles']['input_sha256']!=inputs[paths['binary_modal']]:raise ValueError('Binary profile reduction refers to a changed modal output')
    for item in cache['summary']['inputs'].values():
        # Summary paths are relative to its explicit config directory.
        path=(root/'calculations/option_b/pass4/optics/configs'/item['path']).resolve()
        if sha(path)!=item['sha256']:raise ValueError('Optical summary dependency changed: '+str(path))
        inputs[str(path.relative_to(root))]=item['sha256']
    def locate(name,pointer):
        value=cache[name]
        for key in pointer.strip('/').split('/'):value=value[int(key)] if isinstance(value,list) else value[key]
        return value
    def pick(name,pointer,units='dimensionless',stat='recorded diagnostic',preparation=None):
        token=locate(name,pointer)
        item={'source':paths[name],'selector':pointer,'original_literal':token,'units':units,
              'statistic_window':stat,'preparation':preparation or {}}
        records.append(item);print(json.dumps(item),flush=True)
        if token is None:return None
        value=float(token)
        if not np.isfinite(value):raise ValueError('Nonfinite selected value; raw token retained')
        return value
    def save(fig,name,selection):
        path=out/(name+'.pdf');fig.savefig(path,metadata={'Creator':'Paper 2 completed-output optical renderer','CreationDate':None,'ModDate':None});plt.close(fig)
        outputs.append({'path':path.name,'sha256':sha(path),'selection_rule':selection})
    def layout(height=5.8):
        fig=plt.figure(figsize=(8.2,height),constrained_layout=True)
        grid=fig.add_gridspec(2,2,height_ratios=[1,.85])
        return fig,[fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:])]
    blue='#126782';orange='#c05d20';purple='#6b4897';green='#287c56';red='#a33a37'

    # Uniform preparations: delayed arrival and energy destination are separate.
    fig,axes=layout(6.1)
    names=['width_0_binary','width_0_cut','width_4','width_8','width_16','width_32']
    labels=['0 (binary)','0 (cut)','4','8','16','32']
    ticklabels=['0\nbinary','0\ncut','4','8','16','32'];positions=np.arange(len(names))
    colors=['#111111','#777777',blue,orange,purple,red]
    def modal_source(name):return 'binary_modal' if name=='width_0_binary' else 'modal'
    def profile_source(name):return 'binary_profiles' if name=='width_0_binary' else 'profiles'
    trans=[];left=[];central=[];right=[];bands=[];empty=[]
    bandkey='actual_semidiscrete_carrier__0.0025'
    for name in names:
        source=modal_source(name);base='/cases/'+name
        trans.append(pick(source,base+'/archived_completion/transmitted_plane_fraction',stat='net detector flux / initial energy at common endpoint',preparation={'case':name}))
        for field,array in [('energy_left',left),('energy_middle',central),('energy_right',right)]:
            array.append(pick(source,base+'/archived_final_sample/'+field,stat='final regional energy / initial energy; strict region masks omit boundary nodes',preparation={'case':name}))
        series=locate(source,base+'/time_series');index=len(series)-1
        bands.append(pick(source,base+f'/time_series/{index}/critical_band_fractions/'+bandkey+'/global_fraction',stat='global transition-band edge energy plus adjacent-node kinetic energy / initial energy',preparation={'case':name,'halfwidth':0.0025,'threshold':'actual semidiscrete carrier'}))
        empty.append(locate(source,base+'/critical_bands/'+bandkey+'/empty'))
        pick(source,base+'/critical_bands/'+bandkey+'/f_star',stat='actual semidiscrete carrier critical fraction')
        pick(source,base+'/critical_bands/'+bandkey+'/halfwidth',stat='declared transition-band selection halfwidth')
        annotation={'source':paths[source],'selector':base+'/critical_bands/'+bandkey+'/empty','empty_sampled_band':empty[-1]}
        annotations.append(annotation);print(json.dumps(annotation),flush=True)
    axes[0].plot(positions[1:],trans[1:],'o-',color=blue,ms=5,label='Interval-averaged law')
    axes[0].plot(positions[0],trans[0],marker='s',ls='',mfc='white',mec='black',ms=6,label='Binary assignment')
    axes[0].legend(loc='lower left',fontsize=9.5)
    axes[0].set(yscale='log',xticks=positions,xticklabels=ticklabels,xlabel=r'Transition width $\ell$',ylabel='Detector energy fraction',title='(a) Uniform guide: finite-window flux')
    for values,label,color in [(left,'Left',orange),(central,'Central',purple),(right,'Right of central region',green)]:
        bottom=np.zeros(len(names)) if label=='Left' else np.array(left) if label=='Central' else np.array(left)+central
        axes[1].bar(positions,values,bottom=bottom,width=.65,label=label,color=color,alpha=.76)
    for i,value in enumerate(bands):
        if not empty[i]:axes[1].scatter(i,value,marker='D',s=35,facecolors='white',edgecolors='black',zorder=5)
        else:axes[1].scatter(i,0,marker='x',s=30,color='black',zorder=5,clip_on=False)
    handles,leglabels=axes[1].get_legend_handles_labels()
    handles.extend([Line2D([],[],marker='D',ls='',mfc='white',mec='black'),Line2D([],[],marker='x',ls='',color='black')])
    leglabels.extend(['Transition-band overlap','Empty sampled band'])
    axes[1].legend(handles,leglabels,loc='upper center',bbox_to_anchor=(.5,-.40),ncol=2,columnspacing=.8,handlelength=1.2,fontsize=9.5)
    axes[1].set(xticks=positions,xticklabels=ticklabels,xlabel=r'Transition width $\ell$',ylabel='Final energy / initial energy',ylim=(-.025,1.045),title='(b) Energy destination and band overlap')
    slab_thickness=pick('modal','/cases/width_0_cut/config/H0','guide length','prescribed nominal slab thickness')
    axes[2].axvspan(-slab_thickness/2,slab_thickness/2,color='.93',label='Nominal slab')
    for name,label,color in zip(names,labels,colors):
        source=modal_source(name);base='/cases/'+name+'/carrier_mode/profile';coords=locate(source,base+'/normal_coordinate');xx=[];yy=[]
        for j in range(len(coords)):
            coord=pick(source,base+'/normal_coordinate/'+str(j),'guide length','normal grid coordinate')
            if abs(coord)>120:continue
            re=pick(source,base+'/U/real/'+str(j),'normalized angular amplitude','carrier eigenprofile; U(center)=1')
            im=pick(source,base+'/U/imag/'+str(j),'normalized angular amplitude','carrier eigenprofile; U(center)=1')
            amplitude=float(np.hypot(re,im));xx.append(coord);yy.append(amplitude)
            derived.append({'figure':'width_sweep.pdf','panel':'c','source':paths[source],'real_selector':base+'/U/real/'+str(j),
                            'imag_selector':base+'/U/imag/'+str(j),'transform':'hypot(real,imag)','plotted_literal':repr(amplitude)})
        axes[2].plot(xx,yy,color=color,label=r'$\ell=$'+label,lw=1.4,ls='--' if name=='width_0_binary' else '-')
        pick(profile_source(name),'/cases/'+name+'/peak_to_center_ratio',stat='carrier |U| peak / center; supports broad-profile interpretation')
    critical=pick('cusp','/cases/1/critical_locations/nominal/w_star','guide length','nominal r=0.05 quintic critical position')
    fstar=pick('cusp','/cases/1/critical_locations/nominal/f_star',stat='nominal critical fraction')
    peak=pick('cusp','/cases/1/discrete_positive_interface_peak_w','guide length','actual positive mesh peak at nominal r=0.05')
    amp=pick('cusp','/cases/1/interface_peak_over_center',stat='discrete cusp amplitude')
    for location in [-critical,critical]:axes[2].axvline(location,color='.5',ls=':',lw=.8)
    axes[2].annotate('Critical-layer cusp',xy=(peak,amp),xytext=(78,1.21),ha='center',fontsize=8,arrowprops={'arrowstyle':'->','lw':.7})
    axes[2].text(-80,1.19,r'$f_*=$'+f'{fstar:.4f}',ha='center',fontsize=8)
    axes[2].set_ylim(.12,1.3)
    axes[2].set(xlabel='Bulk-normal coordinate w',ylabel=r'$|U(w)|/|U(0)|$',title='',xlim=(-120,120))
    axes[2].legend(loc='upper center',bbox_to_anchor=(.5,-.25),ncol=4,fontsize=9.5,columnspacing=1.1)
    axes[2].set_title('(c) Launched normal profiles',loc='left')
    save(fig,'width_sweep','Five interval-averaged uniform Cartesian preparations plus the explicitly authorized binary coefficient-assignment control at one common endpoint. The binary point is not connected to the width sequence: interval-centroid phase assignment changes discrete directional phase measures and the tie convention; it is not an unchanged-law face alignment or fitted-sharp equivalence. Panel(a) detector flux is a finite-window transport statistic, not absorption. Panel(b) strict-region energy fractions; diamonds are an overlapping global transition-band diagnostic, not an additional part of the stacked energy. Pure phases are excluded; crosses mark empty sampled bands. Band halfwidth0.0025 uses each actual semidiscrete carrier f_star. Panel(c) reconstructed eigenprofile amplitude, restricted to |w|<=120; nominal slab shading is a geometric annotation. Every marker and empty-mask flag is selected from completed output; no partial-window mean-delay surrogate or imputed binary value.')

    # Three sharp meshes: spatial speed, thinning and thickening arrivals.
    fig,axes=layout(5.9);levelnames=['coarse','primary','refined'];ticks=['768','1536','3072','Estimate']
    base='/three_mesh/uniform_group_speed'
    speeds=[pick('summary',base+'/values_coarse_primary_refined/'+str(i),'guide speed','uniform semidiscrete center-frequency group speed') for i in range(3)]
    estimate=pick('summary',base+'/richardson_estimate','guide speed','three-level Richardson estimate')
    order=pick('summary',base+'/observed_order',stat='three-level spatial order, not time convergence')
    continuum=pick('prior','/three_mesh/discrete_group_speed/continuum_comparator','guide speed','fixed continuum group speed')
    axes[0].plot(range(3),speeds,'o-',color=blue,label='Discrete center-frequency\nspeed')
    axes[0].axhline(continuum,color='black',lw=.9,label='Continuum group speed')
    if estimate is not None:axes[0].scatter(3,estimate,marker='D',facecolors='white',edgecolors=blue,label='Richardson estimate')
    axes[0].set(xticks=range(4),xticklabels=ticks,ylabel='Speed (guide units)',title='(a) Spatial group-speed convergence')
    axes[0].legend(loc='lower right',fontsize=9.5)
    if order is not None:axes[0].text(.04,.94,f'Spatial p = {order:.3f}',transform=axes[0].transAxes,va='top',fontsize=9)
    for axis,shape,title in [(axes[1],'thin','(b) Thinning delay'),(axes[2],'thick','(c) Thickening delay')]:
        for key,label,color,marker in [('half_input_delay','Half-input',blue,'o'),('flux_mean_delay','Flux mean',orange,'s')]:
            pointer='/three_mesh/'+shape+'/'+key
            values=[pick('summary',pointer+'/values_coarse_primary_refined/'+str(i),'substrate time',shape+' minus uniform, matched mesh') for i in range(3)]
            axis.plot(range(3),[np.nan if v is None else v for v in values],marker=marker,color=color,label=label)
            est=pick('summary',pointer+'/richardson_estimate','substrate time','three-level joint space/time Richardson estimate')
            if est is not None:axis.scatter(3,est,marker=marker,facecolors='white',edgecolors=color)
        carrier=pick('summary','/three_mesh/'+shape+'/carrier_comparators/1','substrate time','fixed monochromatic continuum comparison')
        weighted=[pick('summary','/three_mesh/'+shape+'/packet_spectral_comparators/'+level+'/midpoint/energy_weighted_mean_delay','substrate time',
                       'actual initial packet energy weights; midpoint temporal frequencies; adiabatic reflection-free full-window continuum reference') for level in levelnames]
        axis.axhline(carrier,color='.45',lw=.9,ls='--',label='Carrier continuum')
        axis.plot(range(3),weighted,marker='_',color=purple,ls=':',lw=1,ms=9,label='Packet-weighted continuum')
        axis.set(xticks=range(4),xticklabels=ticks,ylabel='Delay (substrate time)',title=title)
        axis.legend(loc='lower right' if shape=='thin' else 'upper right',fontsize=9.5)
    save(fig,'guided_interface','Three spatial speed levels and two joint-space/time sharp-taper arrival sequences from completed outputs. Open markers are three-point Richardson estimates, not continuum measurements; no order is imposed. Carrier reference and energy-weighted packet reference are distinct. The plotted packet reference uses actual midpoint temporal frequencies and complete-window adiabatic/reflection-free assumptions; alternate semidiscrete frequencies remain in the source JSON.')

    data={'source_root':'..','numbers':records,'derived_display_values':derived,'annotations':annotations,
          'note':'Only completed stored outputs. Categorical positions, empty-mask crosses, slab shading and axis/legend placement are diagram annotations, not data values.'}
    datafile=out/'OPTION_B_FIGURE_DATA.json';datafile.write_text(json.dumps(data,indent=2)+'\n')
    manifest={'renderer_sha256':sha(__file__),'inputs':inputs,'outputs':outputs,'data_file':datafile.name,'data_sha256':sha(datafile)}
    (out/'OPTION_B_FIGURE_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    return {**manifest,'numbers':records,'derived_display_values':derived,'annotations':annotations}


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();render_option_b_figures(a.input,a.output)


if __name__=='__main__':main()
