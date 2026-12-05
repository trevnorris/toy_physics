"""Execute independent engines and ablate the comparator, domains and message checks."""
import copy
import json
import os
import re
import subprocess
import sys
from fractions import Fraction
import sympy as sp
from sympy.parsing.mathematica import parse_mathematica
from common import ROOT, guard, read, require, write

KEYS = ({"bv"+str(i) for i in range(6)} | {"dim"+str(i) for i in range(6)} |
        set("window_small2 window_small3 pv_equivalence moment_min moment_location phi_origin psi_origin window levinson heat_lead well_log_derivative shift_P shift_K shift_slope phase_force euler_lower acoustic time_det hydrostatic_power unimod_fixed unimod_Hi global_trace".split()))

def diagnostics(stdout, stderr, obj):
    if "::" in stdout+stderr+json.dumps(obj):
        raise ValueError("message line")
    if obj.get("kernel_messages") != 0 or stdout.strip()!='{"kernel_messages":0}' or stderr.strip():
        raise ValueError("kernel summary")
def parse_expression(value):
    return parse_mathematica(value.replace("beta","pBeta")).xreplace({sp.Symbol("pBeta"):sp.Symbol("beta")})

def compare(left, right):
    for side in (left,right):
        require(set(side["expressions"])==KEYS,"object set")
        require(set(side["masses"])=={"bilayer","heavy"},"mass case set")
        for case,count in (("heavy",1),("bilayer",5)):
            ms=[Fraction(x) for x in side["masses"][case]]
            require(len(ms)==count and all(x>=0 for x in ms) and ms==sorted(set(ms)),"mass domain")
    for case in left["masses"]:
        require([Fraction(x) for x in left["masses"][case]]==[Fraction(x) for x in right["masses"][case]],"mass disagreement")
    for key in sorted(KEYS):
        p=sp.sympify(left["expressions"][key],locals={"xi":sp.Symbol("xi"),"beta":sp.Symbol("beta")})
        q=parse_expression(right["expressions"][key])
        require(sp.cancel(p-q)==0,"disagreement "+key)
        if key.startswith("dim"):
            require(p==0,"dimension residual")
    require(left["masses"]["bilayer"][0]=="0","zero mode")

def main():
    guard()
    target=ROOT/"calculations"
    target.mkdir(exist_ok=True)
    if sys.argv[1:]==["--saved"]:
        proc=subprocess.CompletedProcess([],0,(target/"wolfram.stdout").read_text(),(target/"wolfram.stderr").read_text())
    else:
        subprocess.run([sys.executable,"-B",str(ROOT/"verify_sympy.py")],check=True,cwd=ROOT)
        proc=subprocess.run(["wolframscript","-file",str(ROOT/"verify.wl")],capture_output=True,text=True,cwd=ROOT)
        (target/"wolfram.stdout").write_text(proc.stdout)
        (target/"wolfram.stderr").write_text(proc.stderr)
        require(proc.returncode==0,"Wolfram exit "+str(proc.returncode))
    left,right=read(target/"sympy.json"),read(target/"wolfram.json")
    diagnostics(proc.stdout,proc.stderr,right)
    compare(left,right)
    controls=[]
    def rejected(label,operation,reason):
        try:
            operation()
        except ValueError as exc:
            require(str(exc)==reason,(label,str(exc)))
            controls.append(label)
        else:
            raise ValueError("control escaped "+label)
    for key in sorted(KEYS):
        bad=copy.deepcopy(right)
        bad["expressions"][key]="("+bad["expressions"][key]+")+1"
        rejected("corrupt "+key,lambda:compare(left,bad),"disagreement "+key)
    for label,mut,reason in [
          ("missing object",lambda obj:obj["expressions"].pop("window"),"object set"),
          ("absent mass list",lambda obj:obj["masses"].pop("heavy"),"mass case set"),
          ("negative mass",lambda obj:obj["masses"]["heavy"].__setitem__(0,"-4"),"mass domain"),
          ("truncated spectrum",lambda obj:obj["masses"]["bilayer"].pop(),"mass domain"),
          ("different spectrum",lambda obj:obj["masses"]["bilayer"].__setitem__(1,"3/2"),"mass disagreement")]:
        bad=copy.deepcopy(right);mut(bad)
        rejected(label,lambda:compare(left,bad),reason)
    for where in ["stdout","stderr","object","count","missing summary"]:
        a,b,o=proc.stdout,proc.stderr,copy.deepcopy(right)
        if where=="stdout":a+="test"+"::"+"tag"
        if where=="stderr":b+="test"+"::"+"tag"
        if where=="object":o["probe"]="test"+"::"+"tag"
        if where=="count":o["kernel_messages"]=1
        if where=="missing summary":a=""
        rejected("guard "+where,lambda:diagnostics(a,b,o),"message line" if where in ["stdout","stderr","object"] else "kernel summary")
    write(target/"paired.json",dict(expressions=sorted(KEYS),exact_mass_lists=left["masses"],rejected_controls=controls,
         kernel_messages=right["kernel_messages"],diagnostic_lines=0,unresolved=[]))
if __name__=="__main__":
    main()

