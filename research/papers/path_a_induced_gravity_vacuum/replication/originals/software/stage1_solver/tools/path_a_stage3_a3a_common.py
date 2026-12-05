"""Immutable inputs, cases and incremental guard-only output for A3a."""
import hashlib
import json
import math
import os
from fractions import Fraction as F
from pathlib import Path
import subprocess

from path_a_stage1_a1_r2_boundary import beta_weights

ROOT = Path(__file__).resolve().parents[3]
PREFIX = "path_a_stage3_a3a"
DATA = ROOT / "research/pde_ledger_v3/_measurements" / (PREFIX + "_data")
SCRATCH = ROOT / "_scratch" / PREFIX
SPECTRUM = DATA.parent / "path_a_stage1_a1_data/r3_spectrum.json"
SPECTRUM_SHA = "b9c02ece7403099e9f4b1dc2fb1fd1fe7500993aa2c689f42d433d061c392479"
LOCK = "c7ed4d062c31494af4524557bdb432f7d8ecc9ad"
MASS = ["0",".1",".5","1","2","5","10","20"]
XI = ["0","-1/2","1/12","1/6"]
BILAYER_XI = ["0","1/12","1/8","3/20","47/300","1/6"]
RATIOS = ["1",".5",".3",".2",".1",".05",".01"]
POPS = {"PathB": (5,0,1), "Mix1": (4,1,1), "Mix2": (10,1,1)}
SCALE = F(1)

def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

class Ledger:
    def __init__(self, name):
        invocation = Path(os.environ["S11C_POOLED_GUARD_MANIFEST"])
        if json.loads(invocation.read_text())["pool"] != "path-a-stage3-a3a":
            raise ValueError("Incorrect guard pool")
        if subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()!=LOCK or sha(SPECTRUM)!=SPECTRUM_SHA:
            raise ValueError("Immutable input mismatch")
        self.out=(DATA / (PREFIX+"_"+name+".jsonl")).open("x")
    def emit(self,key,**values):
        print(json.dumps({"object":key,**values},default=str,allow_nan=False),file=self.out,flush=True)

def cases():
    for n in (2,3):
        for m in MASS:
            for x in XI:
                yield dict(group="heavy",n=n,m=m,xi=x)
        for eps in ("0.1","0.01"):
            for N in (1,2,3,5,10,20,50):
                for x in (BILAYER_XI if n==2 and eps=="0.1" and N in (2,5,10,20) else ["0"]):
                    yield dict(group="bilayer",n=n,eps=eps,N=N,xi=x)
        for pop in POPS:
            for r in RATIOS:
                yield dict(group="composite",n=n,pop=pop,r=r)
    for nu in (1,2,3):
        for L in (1,2,5):
            for excess in (False,True):
                yield dict(group="PT",nu=nu,L=L,n=2,excess=excess)

def input_modes(case):
    """Return (spin, xi, mass squared, scale squared, multiplicity) in benchmark units."""
    g=case["group"]
    if g=="heavy":
        return [("scalar",F(case["xi"]),F(case["m"])**2,SCALE,1)]
    if g=="bilayer":
        spec=json.loads(SPECTRUM.read_text(),parse_float=F)
        values=spec["eps_"+case["eps"]+"_FEM_1024"]["lambda_over_kappa2"]
        return [("scalar",F(case["xi"]),mass,SCALE,1) for mass in [F(0),*values[1:case["N"]]]]
    if g=="PT":
        nu=case["nu"]
        return [("scalar",F(0),F(nu**2-j**2),F(case["L"]**2),1) for j in range(1,nu+1)]
    return [(spin,F(0),F(0),F(1) if spin=="scalar" else F(case["r"])**2,num)
            for spin,num in zip(("scalar","Dirac","Maxwell"),POPS[case["pop"]]) if num]

def terms(case):
    entries={}
    for spin,xi,m,L,count in input_modes(case):
        a,p,r=beta_weights(spin,xi)
        for j in range(case["n"]+1):
            d=m+j*L
            c=count*(-1)**j*math.comb(case["n"],j)
            row=entries.setdefault(d,[F(0)]*7)
            for i,v in enumerate([a,*p,*r]):
                row[i]+=c*v
    return entries
