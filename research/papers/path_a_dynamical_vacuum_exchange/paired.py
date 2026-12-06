"""Run the two independent constructions, reject messages and compare exact objects."""
import subprocess
import sys
import sympy as S
from sympy.parsing.mathematica import parse_mathematica
from common import ROOT,guard,read,write,require

def clean(messages,*streams):
    return messages==0 and all(b"::" not in row for stream in streams for row in stream.splitlines())
def main():
    run=guard()
    subprocess.run([sys.executable,"-B","derive.py"],cwd=ROOT,check=True)
    p=subprocess.run(["wolframscript","-file",str(ROOT/"derive.wl")],capture_output=True,cwd=ROOT)
    for name,data in (("kernel.stdout",p.stdout),("kernel.stderr",p.stderr)):
        (run/name).write_bytes(data)
    require(p.returncode==0 and clean(0,p.stdout,p.stderr),"kernel diagnostics")
    wl=read(ROOT/"results/wolfram.json")
    require(clean(wl["kernel_messages"],(ROOT/"results/wolfram.json").read_bytes()),"kernel evidence")
    py=read(ROOT/"results/sympy.json");require(py.keys()==wl["objects"].keys(),"different object names")
    for k,v in py.items():
        left=S.sympify(v,locals={"beta":S.Symbol("beta")});right=parse_mathematica(wl["objects"][k].replace("beta","fluxcoupling")).subs(S.Symbol("fluxcoupling"),S.Symbol("beta"))
        right=right.replace(S.Function("Gamma"),S.gamma)
        difference=left-right
        if k=="fast_fraction":
            domain={S.Symbol(k):S.Symbol(k,positive=True) for k in ("hub","rate","exponent","ampd","ref")}
            difference=difference.xreplace(domain)
        require(S.simplify(difference)==0,(k,v,wl["objects"][k]))
        if k.startswith("ablate"):require(S.simplify(left)!=0,k)
        if k.startswith("dim"):require(left==0,k)
    require(not clean(1,b"") and not clean(0,b"example"+b"::"+b"message") and
            S.simplify(S.sympify(py["euler"])+1-parse_mathematica(wl["objects"]["euler"]))!=0,"negative controls")
    write(ROOT/"results/paired.json",dict(objects=len(py),dimensions=sum(k.startswith("dim") for k in py),
          ablations=[k for k in py if k.startswith("ablate")],kernel_messages=wl["kernel_messages"],marker_lines=0,
          controls=["kernel count","stream marker","corrupted force"]))
if __name__=="__main__":main()
