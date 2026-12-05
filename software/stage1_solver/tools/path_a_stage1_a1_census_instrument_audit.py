#!/usr/bin/env python3
"""Compare interval bank enclosures to an independent complex evaluator."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import MetricKernel,populations
from path_a_stage1_a1_r2_boundary import BoundaryKernel
from path_a_stage1_a1_r2_interval_census_clean import Enclosure,lo,hi,point,iv


def main():
    p=argparse.ArgumentParser();p.add_argument('--outer',type=Path,required=True);p.add_argument('--census',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=100;iv.dps=70;outer=json.loads(a.outer.read_text());census=json.loads(a.census.read_text());out={};reg='R2a';name='Pop-S0_m0';species=dict(populations())[name];b=BoundaryKernel(reg,species);m=MetricKernel(reg,species);crossed=F(0);mapping=b.sheet_map(m,crossed)
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def enc(z):return {'real':mp.nstr(mp.re(z),85),'imag':mp.nstr(mp.im(z),85)}
    for channel,ch in [('FW',0),('FR',1)]:
        key=reg+'_'+name+'_'+channel+'_across_through_m2_0';e=Enclosure(b,ch,crossed,outer[key])
        for st in ['0.000001','0.1','0.5','1','2','3','4','7','8','9','12','16','20','24','32','64']:
            s=F(st);x=mp.mpf(st);raw=[]
            for bank,index in [(1,0),(-1,2)]:
                box=e.endpoint(s,bank)
                # Direct complex evaluation avoids exact-threshold derivative requests.
                offset=bank*1j*mp.mpf('1e-60');direct=m.lorentzian(x+offset,mapping)[ch]/(x+offset)
                center=mp.mpc(point(box.real),point(box.imag));raw.append({'bank':bank,'enclosure_real':[str(lo(box.real)),str(hi(box.real))],'enclosure_imag':[str(lo(box.imag)),str(hi(box.imag))],'center_minus_direct':enc(center-direct),'direct':enc(direct)})
            emit(key+'_s'+st,raw)
        bank_totals={str(bank):sum(mp.mpf(v['phase_integral_enclosure'][0]) for k,v in census.items() if k.startswith(key+'_bank'+str(bank)+'_segment')) for bank in [1,-1]}
        emit(key+'_phase_operands',{'saved_forward_bank_phases':{k:str(v) for k,v in bank_totals.items()},'saved_outer':census[key+'_outer'],'saved_IR':census[key+'_IR'],'saved_count':census[key+'_assessment']})


if __name__=='__main__':main()
