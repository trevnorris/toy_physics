"""Certified finite rectangular sharp-window contours, with explicit scope."""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations, MetricKernel
from path_a_stage1_a1_sharp_series_jet import SharpSeries
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi


def main():
    p=argparse.ArgumentParser();p.add_argument('--population',required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--reuse',type=Path,required=True);a=p.parse_args()
    mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;out={}
    def text(x):return mp.nstr(x,85)
    def enc(z):return {'real':text(mp.re(z)),'imag':text(mp.im(z))}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    species=dict(populations())[a.population];model=SharpSeries(species);direct=MetricKernel('R1',species)
    emit('scope',{'regulator':'R1','population':a.population,'entire_series_order':model.order,'interval_dps':100,'contours':'Rectangles Re(z) in [-R,R], Im(z) in [0.001,R] or [-R,-0.001], R=40,80,160. The axis strip is explicitly outside these finite contours.','integral':'Exact local primitive Log H on each zero-excluding image rectangle, H=K/z. The integer is enclosed by outward interval arithmetic, not inferred from a sampled phase plot.','sheets':'Physical and monodromy +1 across the unique physical threshold. The -1 orientation follows by complex conjugation.','global_scope':'These counts complement the separately proved infinite sharp pole family. They do not claim the unbounded exterior or the excluded axis strip is empty.'})
    previous=json.loads(a.reuse.read_text())
    emit('reused_evaluator_source',str(a.reuse))
    for key,row in previous.items():
        if key.startswith('independent_evaluator_'):emit(key,row)
    def point(z):return iv.mpc(iq(z[0]),iq(z[1]))
    def rect(u,v):return iv.mpc(iv.mpf([iq(min(u[0],v[0])).a,iq(max(u[0],v[0])).b]),iv.mpf([iq(min(u[1],v[1])).a,iq(max(u[1],v[1])).b]))
    def arg(z):return iv.atan2(z.imag,z.real)
    def excludes(z):return lo(z.real)>0 or hi(z.real)<0 or lo(z.imag)>0 or hi(z.imag)<0
    for ch,channel in enumerate(['FW','FR']):
        for adjacent in [0,1]:
            sheet='physical' if adjacent==0 else 'adjacent_plus1'
            for bank in [1,-1]:
                for R in [40,80,160]:
                    if adjacent and model.mass==0 and sum(model.poly[ch][l]/F(2*l+1) for l in range(3))==0:
                        emit(channel+'_'+sheet+'_bank'+str(bank)+'_R'+str(R)+'_assessment',{'identical_to':channel+'_physical_bank'+str(bank)+'_R'+str(R)+'_assessment','reason':'The exact massless curvature logarithm coefficient and its monodromy vanish.'})
                        continue
                    ymin,ymax=(F(1,1000),F(R)) if bank==1 else (F(-R),F(-1,1000))
                    corners=[(-F(R),ymin),(F(R),ymin),(F(R),ymax),(-F(R),ymax),(-F(R),ymin)]
                    key=channel+'_'+sheet+'_bank'+str(bank)+'_R'+str(R);phase=iv.mpf(0);pieces=[];cache={}
                    if key+'_assessment' in previous and key+'_raw' in previous:
                        emit(key+'_raw',previous[key+'_raw']);emit(key+'_assessment',previous[key+'_assessment']);emit(key+'_reuse',str(a.reuse));continue
                    def endpoint(z):
                        if z not in cache:cache[z]=model.H(point(z),ch,adjacent,True)
                        return cache[z]
                    for edge,(u,v) in enumerate(zip(corners[:-1],corners[1:])):
                        stack=[(u,v,0)]
                        while stack:
                            left,right,depth=stack.pop();box=model.H(rect(left,right),ch,adjacent,True)
                            if excludes(box):
                                l=endpoint(left);r=endpoint(right);change=arg(r*iv.mpc(l.real,-l.imag))
                                if hi(change)-lo(change)<mp.mpf('1e-30'):
                                    phase+=change;pieces.append({'start':list(map(str,left)),'end':list(map(str,right)),'phase_enclosure':[text(lo(change)),text(hi(change))]});continue
                            middle=tuple((x+y)/2 for x,y in zip(left,right));stack.append((middle,right,depth+1));stack.append((left,middle,depth+1))
                        emit(key+'_edge'+str(edge),{'partial_phase_interval':[text(lo(phase)),text(hi(phase))],'accepted_segments':len(pieces)})
                    winding=phase/(2*iv.pi);emit(key+'_raw',{'winding_interval':[text(lo(winding)),text(hi(winding))],'zero_excluding_segments':pieces})
                    low=mp.ceil(lo(winding));high=mp.floor(hi(winding));count=int(low) if low==high else None
                    emit(key+'_assessment',{'unique_integer':count,'zero_count_inside_this_contour':count,'coordinate_catalog':'Separate isolation; this count alone supplies no coordinates.'})
    emit('coverage',{'channels':2,'sheets':2,'half_planes':2,'nested_rectangles':3})


if __name__=='__main__':main()
