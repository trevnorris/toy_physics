"""Full continuum KK argument counts on specified finite physical-sheet boxes."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
from path_a_stage1_a1_r3_smooth_enclosed_contour import EnclosedTower,upper

def main():
    p=argparse.ArgumentParser();p.add_argument('--brackets',type=Path,required=True);p.add_argument('--audit',type=Path,required=True);p.add_argument('--mesh',type=int,required=True);p.add_argument('--population',required=True);p.add_argument('--channel',type=int,choices=[0,1],required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--lower-imag',default='1');a=p.parse_args()
    mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;data=json.loads(a.brackets.read_text());audit=json.loads(a.audit.read_text());out={}
    def enc(x):return [mp.nstr(lo(x),85),mp.nstr(hi(x),85)]
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('scope',{'epsilon':data['continuum_operands']['epsilon'],'population':a.population,'channel':['FW','FR'][a.channel],'sheet':'physical','mesh':a.mesh,'domain':'Rectangles -R<=Re(z)<=R, lower_imag<=Im(z)<=R. Reflected rectangles follow by conjugation. The real-axis strip and unbounded exterior are explicitly excluded.','lower_imag':a.lower_imag,'radii':[40,80,160],'integral':'Exact local Log H primitives on convex comparison images which exclude zero, with a uniform physical-comparison Rouche inequality on every segment. H=K/z; no origin is inside these rectangles.','input_audit':audit['coverage']})
    if not audit['coverage']['all_evaluated_transfer_subtractions_strictly_signed'] or not audit['coverage']['finite_cell_phase_verified']:raise ArithmeticError('Continuum input audit unresolved.')
    model=EnclosedTower(data,a.mesh,dict(populations())[a.population],a.channel);result=[]
    def point(z):return iv.mpc(iq(z[0]),iq(z[1]))
    for R in [40,80,160]:
        vertices=[(-F(R),F(a.lower_imag)),(F(R),F(a.lower_imag)),(F(R),F(R)),(-F(R),F(R)),(-F(R),F(a.lower_imag))];cache={};phase=iv.mpf(0);pieces=[];unresolved=[]
        def endpoint(z):
            if z not in cache:cache[z]=model.H(point(z))
            return cache[z]
        for edge in range(4):
            stack=[(vertices[edge],vertices[edge+1],0)]
            while stack:
                left,right,depth=stack.pop();z=iv.mpc(iv.mpf([iq(min(left[0],right[0])).a,iq(max(left[0],right[0])).b]),iv.mpf([iq(min(left[1],right[1])).a,iq(max(left[1],right[1])).b]));value=model.H(z);margin=None;error=None
                if lo(abs(value))>0:
                    variation,_,_=model.integral_bounds(z,subdivisions=16);error=upper((model.A_error/2 if a.channel==0 else model.A_error)+model.scale*abs(z)*(variation+model.tail_uncertainty(z)));margin=lo(abs(value))-hi(error)
                    if margin>0:
                        l,r=endpoint(left),endpoint(right);prod=r*iv.mpc(l.real,-l.imag);change=iv.atan2(prod.imag,prod.real)
                        if hi(change)-lo(change)<mp.mpf('1e-30'):
                            phase+=change;piece={'edge':edge,'left':list(map(str,left)),'right':list(map(str,right)),'comparison_modulus_lower':mp.nstr(lo(abs(value)),85),'complete_H_error_upper':mp.nstr(hi(error),85),'phase_increment':enc(change)};pieces.append(piece)
                            emit('R'+str(R)+'_segment_'+str(len(pieces)-1),piece);continue
                if depth>=55:
                    row={'edge':edge,'left':list(map(str,left)),'right':list(map(str,right)),'comparison_image':{'real':enc(value.real),'imag':enc(value.imag)},'full_H_error':None if error is None else enc(error)};unresolved.append(row);emit('R'+str(R)+'_unresolved_'+str(len(unresolved)),row);break
                mid=((left[0]+right[0])/2,(left[1]+right[1])/2);stack.extend([(mid,right,depth+1),(left,mid,depth+1)])
            if unresolved:break
        winding=phase/(2*iv.pi);emit('R'+str(R)+'_raw',{'winding_interval':enc(winding),'segments':len(pieces),'unresolved':unresolved})
        low,high=mp.ceil(lo(winding)),mp.floor(hi(winding));count=int(low) if not unresolved and low==high else None
        emit('R'+str(R)+'_assessment',{'full_continuum_zero_count':count,'domain':{'Re':[-R,R],'Im':[a.lower_imag,R]},'full_KK_uncertainty_retained':True});result.append(count)
    emit('coverage',{'finite_counts':result,'all_three_counts_enclosed':all(n is not None for n in result),'global_census':False,'axis_strip_excluded':a.lower_imag})

if __name__=='__main__':main()
