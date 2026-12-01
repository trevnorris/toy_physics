#!/usr/bin/env python3
"""Reduce completed Pass 4 optical outputs without any numerical evolution."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()


def selected(obj,test): return next(r for r in obj['rows'] if r.get('test')==test)


def convergence(values):
    coarse,primary,fine=values; d1=coarse-primary; d2=primary-fine
    ratio=d1/d2 if d2!=0 else None
    p=math.log2(ratio) if ratio is not None and ratio>0 else None
    extrap=fine+(fine-primary)/(ratio-1) if p is not None and p>0 and ratio!=1 else None
    return {'values_coarse_primary_refined':values,'coarse_minus_primary':d1,'primary_minus_refined':d2,
            'adjacent_difference_ratio':ratio,'observed_order':p,'richardson_estimate':extrap,
            'status':'positive_order' if extrap is not None else 'no_positive_order_extrapolation',
            'scope':'Three-point leading-error estimate; no assumed order, monotonicity or asymptotic-limit assertion'}


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args(); cfg=json.loads(a.input.read_text())
    result={'status':'partial','role':'author-written stored-output reduction; not independent review',
            'source_sha256':digest(Path(__file__)),'input_sha256':digest(a.input),'inputs':{},'missing':[],
            'sharp_runs':{},'three_mesh':{},'uniform_widths':{}}
    cache={}
    def load(key,path):
        p=(a.input.parent/path).resolve()
        if not p.exists(): result['missing'].append({'key':key,'path':path}); return None
        obj=json.loads(p.read_text()); result['inputs'][key]={'path':path,'sha256':digest(p)}; cache[key]=obj; return obj
    for name,path in cfg['sharp_runs'].items():
        obj=load(name,path)
        if obj is None: continue
        completed=[r for r in obj['rows'] if r.get('test')=='completed']
        if not completed: result['missing'].append({'key':name,'reason':'not_completed'}); continue
        final=[r for r in obj['rows'] if r.get('test')=='sample'][-1]
        result['sharp_runs'][name]={'setup':selected(obj,'setup'),'eigenmode':selected(obj,'initial_eigenmode'),
                                  'comparator':selected(obj,'optical_comparator'),'completed':completed[-1],
                                  'final_sample':final,'initial_sample':next(r for r in obj['rows'] if r.get('test')=='sample')}
    modal=load('modal',cfg['modal']); spectral=load('spectral',cfg['spectral'])
    for key,obj in [('modal',modal),('spectral',spectral)]:
        if obj is not None and obj.get('status')!='completed': result['missing'].append({'key':key,'reason':'not_completed'})
    for width,path in cfg['uniform_widths'].items():
        name='uniform_width_'+width; obj=load(name,path)
        if obj is None: continue
        initial=selected(obj,'initial_eigenmode'); final=[r for r in obj['rows'] if r.get('test')=='sample'][-1]
        complete=[r for r in obj['rows'] if r.get('test')=='completed']
        if not complete: result['missing'].append({'key':name,'reason':'not_completed'}); continue
        geom=selected(obj,'optical_comparator')
        entry={'width':float(width),'grid_cg':initial['grid_cg'],'detector_fraction':complete[-1]['transmitted_plane_fraction'],
               'left_fraction':final['energy_left'],'central_fraction':final['energy_middle'],'right_fraction':final['energy_right'],
               'centroid':final['centroid'],'observation_time':final['t'],'detector_x':geom['detector_x'],'xstart':geom['xstart'],
               'negative_reference_fraction':complete[-1]['reflected_plane_fraction'],
               'max_relative_energy_error':complete[-1]['max_relative_energy_error'],
               'regional_time_series':[{'t':r['t'],'left':r['energy_left'],'central':r['energy_middle'],'right':r['energy_right'],'centroid':r['centroid']}
                                       for r in obj['rows'] if r.get('test')=='sample'],
               'regional_definition':'x<-W, abs(x)<W, x>W; nodes exactly at region boundaries omitted'}
        modalname='width_0_cut' if width=='0' else 'width_'+width
        if modal is not None and modalname in modal.get('cases',{}):
            m=modal['cases'][modalname]
            entry['modal_diagnostic']={'source_selector':'/cases/'+modalname,'status':m.get('status'),'carrier_mode':m.get('carrier_mode'),
                                       'group':m.get('group'),'critical_bands':m.get('critical_bands'),
                                       'critical_band_global_ranges':m.get('critical_band_global_ranges'),
                                       'max_absolute_archived_differences':m.get('max_absolute_archived_differences'),
                                       'final_critical_band_fractions':m['time_series'][-1]['critical_band_fractions'] if m.get('time_series') else None}
        result['uniform_widths'][width]=entry
    levels=['coarse','primary','refined']
    for shape in ['thin','thick']:
        if not all(shape+'_'+level in result['sharp_runs'] and 'uniform_'+level in result['sharp_runs'] for level in levels): continue
        output={}
        for statistic,field in [('half_input_delay','half_input_flux_time'),('flux_mean_delay','conditional_flux_mean_arrival')]:
            vals=[]
            for level in levels:
                t=result['sharp_runs'][shape+'_'+level]['completed'][field]
                u=result['sharp_runs']['uniform_'+level]['completed'][field]
                vals.append(t-u if t is not None and u is not None else None)
            output[statistic]=convergence(vals) if all(v is not None for v in vals) else {'values_coarse_primary_refined':vals,'status':'missing_arrival','observed_order':None,'richardson_estimate':None}
        output['carrier_comparators']=[result['sharp_runs'][shape+'_'+level]['comparator']['geometric_optics_delay'] for level in levels]
        if spectral is not None:
            output['packet_spectral_comparators']={level:spectral['cases'][level].get('spectral_references',{}).get(shape) for level in levels if level in spectral.get('cases',{})}
            output['flux_mean_minus_spectral_reference']={}
            for convention in ['semidiscrete','midpoint']:
                output['flux_mean_minus_spectral_reference'][convention]=[
                    output['flux_mean_delay']['values_coarse_primary_refined'][i]-output['packet_spectral_comparators'][level][convention]['energy_weighted_mean_delay']
                    if level in output['packet_spectral_comparators'] and output['packet_spectral_comparators'][level] is not None and output['flux_mean_delay']['values_coarse_primary_refined'][i] is not None else None
                    for i,level in enumerate(levels)]
        result['three_mesh'][shape]=output
    if all('uniform_'+level in result['sharp_runs'] for level in levels):
        result['three_mesh']['uniform_group_speed']=convergence([result['sharp_runs']['uniform_'+level]['eigenmode']['grid_cg'] for level in levels])
        result['three_mesh']['uniform_group_speed']['scope']='Semidiscrete spatial convergence; arrival diagnostics jointly refine space/time'
    result['status']='completed' if not result['missing'] else 'incomplete'
    a.output.parent.mkdir(parents=True,exist_ok=True); a.output.write_text(json.dumps(result,indent=2,allow_nan=True)+'\n')
    print(json.dumps(result,allow_nan=True),flush=True)
    if result['missing']: raise SystemExit('Missing/incomplete inputs; raw partial reduction retained')
    def finite(obj):
        if isinstance(obj,float): return math.isfinite(obj)
        if isinstance(obj,dict): return all(finite(v) for v in obj.values())
        if isinstance(obj,list): return all(finite(v) for v in obj)
        return True
    if not finite(result): raise SystemExit('Nonfinite result; raw reduction retained')


if __name__=='__main__': main()
