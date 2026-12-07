"""Paths, durable outputs and the fixed ensemble definitions."""
from pathlib import Path
import itertools
import json
import numpy as np

ROOT=Path(__file__).resolve().parents[3]
SCRIPTS=Path(__file__).resolve().parent
DATA=ROOT/"research/pde_ledger_v3/_measurements/model_m_stage1c_data"
RUN=ROOT/"_scratch/s11c/model-m-stage1c"
OLD=DATA.parent/"model_m_stage1b_pilot_data"
def save(path, obj):
    tmp=path.with_suffix(path.suffix+".part")
    tmp.write_text(json.dumps(obj,allow_nan=False,indent=1)+"\n")
    tmp.replace(path)
def load(path):
    return json.loads(path.read_bytes())
def wall(w,h,lw):
    if not h:return np.zeros_like(np.asarray(w),dtype=float)
    z=np.arcsinh(3.)*np.tan(np.pi*np.asarray(w)/lw)/np.tan(np.pi*h/(2*lw))
    return 1/(1+(np.sinh(np.clip(z,-60,60))/3)**2)
def ensembles():
    cases=[]
    def add(kind,lt,ls,lw,h,lo,hi,rep=0,winding=0):
        name=f"{kind}-{lt}-{ls}-{lw}-H{h}-b{int(round(100*hi))}-r{rep}-q{winding}"
        cases.append(dict(name=name,kind=kind,lt=lt,ls=ls,lw=lw,h=h,lo=lo,hi=hi,rep=rep,winding=winding,
                          burn=192 if kind!="static" else 240,samples=192 if kind=="static" else 64,
                          stride=3 if kind=="static" else 2,seed=819901+1297*len(cases)))
    for rep in (0,1):
        for n,hi in itertools.product([6,8],[1.27,1.60]):add("cal",n,n,n,0,hi,hi,rep)
    for rep in range(4):
        for h,hi in [(4,1.27),(6,1.27),(8,1.27),(6,1.60)]:add("wall",8,8,24,h,.45,hi,rep)
    for lt,ls in [(12,12),(8,16)]:
        for hi in [.45,1.27]:add("static",lt,ls,16,0,hi,hi)
        for h in ([2,3,4,6] if ls==12 else [2,3,4]):add("static",lt,ls,16,h,.45,1.27)
        for h in ([2,3,4,6] if ls==12 else [2,3]):add("static",lt,ls,16,h,.45,1.60)
    for h in [3,4]:add("static",12,12,24,h,.45,1.27)
    add("static",12,12,16,3,.45,1.27,winding=1)
    return cases
def vectors(ls):
    return [(x,y,z) for x in range(ls//2+1) for y in range(x+1) for z in range(y+1) if x]
