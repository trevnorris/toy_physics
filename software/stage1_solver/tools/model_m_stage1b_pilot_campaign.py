"""Guard child: compile the sampler and distribute independent chains across inherited CPUs."""
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

root=Path("research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation")
scratch=Path("_scratch/s11c/model-m-stage1b-cont")
source=Path(__file__).with_name("model_m_stage1b_pilot_mc.cpp")
def spec(tag,l,w,hot,burn,samples,gap,low,high,H,eta,mode):
    seed=int.from_bytes(hashlib.sha256(tag.encode()).digest()[:8],"little")
    return dict(tag=tag,L=l,W=w,hot=hot,seed=seed,burn=burn,samples=samples,gap=gap,
                low=low,high=high,H=H,eta=eta,mode=mode)
def main():
    phase=sys.argv[1]
    exe=(scratch/("mc-"+phase)).resolve()
    subprocess.run(["g++","-O3","-march=native","-std=c++17",str(source),"-o",str(exe)],check=True)
    configs=[]
    if phase=="hom":
        for l in [8,6,4]:
            for hot in [0,1]:
                configs.append(spec(f"hom-{l}-{hot}",l,l,hot,100,96,2,0,0,0,0,"hom"))
    elif phase=="slab":
        choices=json.loads((root/"transition.json").read_text())
        lo,hi=choices["hybrid_beta_out"],choices["hybrid_beta_in"]
        for l in [10,8,6]:
            for w in [24,16]:
                for h in [4,6,8,0,-1]:
                    for hot in ([0,1] if l==6 and w==16 and h in [0,-1,6] else [int((l+w+h)%3==0)]):
                        low,high=(lo,hi) if h>0 else ((lo,lo) if h==0 else (hi,hi))
                        configs.append(spec(f"box-{l}-{w}-{h}-{hot}",l,w,hot,80,64,2,low,high,max(0,h),0,"slab"))
        for e in [0,.1,.2,.3,.4,.5]:
            for h in [5.5,6.,6.5]:
                for hot in [0,1]:
                    if h==6 and e==0: continue
                    configs.append(spec(f"pin-{e}-{h}-{hot}",6,16,hot,80,64,2,lo,hi,h,e,"slab"))
    else: raise ValueError(phase)
    (root/(phase+"-chains.json")).write_text(json.dumps(configs,indent=2)+"\n")
    def run(c):
        folder=root/c["tag"];folder.mkdir(exist_ok=False)
        args=[str(exe),c["mode"],str(folder)]+[str(c[k]) for k in
              ["L","W","hot","seed","burn","samples","gap","low","high","H","eta"]]
        subprocess.run(args,check=True)
        (folder/"complete").write_text("complete\n")
    workers=len(os.sched_getaffinity(0))
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        for _ in pool.map(run,configs): pass
    print(phase,"chains",len(configs),"cpus",workers,flush=True)
if __name__=="__main__":main()
