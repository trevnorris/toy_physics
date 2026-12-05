#!/usr/bin/env python3
"""Independent cut-bank/complex-kernel comparison and exterior root check."""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_metric_kernel import MetricKernel,populations
from path_a_stage1_a1_r2_boundary import BoundaryKernel


def main():
    p=argparse.ArgumentParser();p.add_argument('--outer',type=Path,required=True);p.add_argument('--axis',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();out={};mp.mp.dps=70
    outer=json.loads(a.outer.read_text());axis=json.loads(a.axis.read_text())
    def enc(z):return {'real':mp.nstr(mp.re(z),60),'imag':mp.nstr(mp.im(z),60)}
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    for reg in ['R2a','R2b2','R2b3']:
        for name,species in populations():
            direct=MetricKernel(reg,species);boundary=BoundaryKernel(reg,species)
            for channel,ch in [('FW',0),('FR',1)]:
                record=outer[reg+'_'+name+'_'+channel+'_physical'];cert=record['exterior_certificate']
                known=axis[reg+'_'+name+'_roots']['sign_crossing_roots'];emit('known_roots_'+reg+'_'+name+'_'+channel,{'exterior_R':None if cert is None else cert['R'],'axis_roots_in_this_channel':[row for row in known if row['channel']==('spin2' if ch==0 else 'spin0')],
                    'known_roots_outside_exterior_radius':[] if cert is None else [row for row in known if row['channel']==('spin2' if ch==0 else 'spin0') and abs(mp.mpf(row['z_over_Lambda2']))>=mp.mpf(cert['R'])]})
            for st in ['0.0003','0.3','3','7','13','29','1000']:
                ss=mp.mpf(st)
                if any(ss==4*mp.mpf(m.numerator)/m.denominator for m in boundary.thresholds):continue
                for crossed in [None,boundary.thresholds[0],boundary.thresholds[-1]]:
                    banks=boundary.banks(ss,crossed);mapping=boundary.sheet_map(direct,crossed);rows=[]
                    for eps in ['1e-20','1e-30']:
                        up=direct.lorentzian(ss+1j*mp.mpf(eps),mapping);down=direct.lorentzian(ss-1j*mp.mpf(eps),mapping)
                        rows.append({'epsilon':eps,'upper_differences':[enc(up[j]/(ss+1j*mp.mpf(eps))-banks[j][0]) for j in range(2)],'lower_differences':[enc(down[j]/(ss-1j*mp.mpf(eps))-banks[j][2]) for j in range(2)]})
                    emit(reg+'_'+name+'_s'+st+'_sheet'+str(crossed),{'s':st,'crossed_mass2':None if crossed is None else str(crossed),'banks':[[enc(v) for v in row] for row in banks],'limit_comparisons':rows})
    emit('coverage',{'scope':'Boundary values are compared with complex analytic evaluation at two decreasing imaginary offsets. No pole locations are fitted by this comparison.'})


if __name__=='__main__':main()
