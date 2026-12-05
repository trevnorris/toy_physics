"""Compare independently reduced exact expressions and both deposited direct tensors."""
import re
import subprocess
import sys
import sympy as S
from sympy.parsing.mathematica import parse_mathematica
from common import ROOT,guard,read,write,require

def parse_wl(text):
    expr=parse_mathematica(re.sub(r"\bff\b","f",text))
    return expr.replace(S.Function("Erf"),S.erf)
def equal(a,b):
    t=a-b
    if t==0: return True
    t=S.expand_log(t,force=True)
    return S.simplify(t)==0
def diagnostics(stdout,stderr,messages):
    require(messages==0 and not any(b"::" in row for data in (stdout,stderr) for row in data.splitlines()),"Wolfram diagnostics")
def main():
    guard()
    if sys.argv[1:]==["--compare-saved"]:
        stdout=(ROOT/"results/kernel.stdout").read_bytes()
        stderr=(ROOT/"results/kernel.stderr").read_bytes()
    else:
        subprocess.run([sys.executable,"-B","derive.py"],cwd=ROOT,check=True)
        p=subprocess.run(["wolframscript","-file",str(ROOT/"derive.wl")],cwd=ROOT,capture_output=True)
        stdout,stderr=p.stdout,p.stderr
        for name,data in (("kernel.stdout",stdout),("kernel.stderr",stderr)):
            (guard()/name).write_bytes(data)
        require(p.returncode==0 and b"::" not in stdout+stderr,"Wolfram invocation")
        (ROOT/"results/kernel.stdout").write_bytes(stdout)
        (ROOT/"results/kernel.stderr").write_bytes(stderr)
    wol=read(ROOT/"results/wolfram.json")
    diagnostics(stdout,stderr,wol["kernel_messages"])
    py=read(ROOT/"results/sympy.json");other=wol["objects"]
    require(set(py)==set(other),"object keys")
    ref=read(ROOT/"evidence/A1/tensor_compare.json")
    cov=read(ROOT/"evidence/A1/bv_sympy.json")["signed_spin_form_factors"]
    counts={};nonzero=0
    for k,raw in py.items():
        a=S.sympify(raw);b=parse_wl(other[k])
        require(equal(a,b),f"{k}: {a} vs {b}")
        if k.startswith("tensor_"):
            _,spin,i,j=k.split("_");row=ref["direct_tensor_"+spin]
            require(equal(a,S.sympify(row["SymPy"][int(i)][int(j)])) and equal(b,parse_wl(row["Wolfram"][int(i)][int(j)])),k)
            nonzero+=int(a!=0);counts[spin]=counts.get(spin,0)+1
    for i in range(6):
        row=cov[("scalar","Dirac","Maxwell")[i//2]]
        require(equal(S.sympify(py["angular"+str(i)]),S.sympify(row[("FW","FR")[i%2]])),str(i))
    faults={k:v for k,v in py.items() if k.startswith("fault") and S.sympify(v)!=0}
    require(all(k in faults for k in ("fault_contact","fault_projector","fault_pv_scale","fault_missing_continuum","fault_dim_3_1")),"form ablations")
    for k,v in py.items():
        if k.startswith("dim_"):require(S.sympify(v)==0,k)
    controls=[]
    for label,args in (("kernel count",(b"",b"",1)),("stdout marker",(b"mock"+"::".encode()+b"diagnostic",b"",0)),("stderr marker",(b"",b"bad::line",0))):
        try: diagnostics(*args)
        except ValueError: controls.append(label)
        else:raise ValueError(label)
    require(not equal(S.sympify(py["angular0"])+1,parse_wl(other["angular0"])),"corrupt operand")
    write(ROOT/"results/paired.json",dict(objects=len(py),tensor_entries=counts,nonzero=nonzero,ward_zeros=sum(counts.values())-nonzero,form_changes=faults,controls=controls+["corrupt operand"],kernel_messages=wol["kernel_messages"],marker_lines=sum(b"::" in line for stream in (stdout,stderr,(ROOT/"results/wolfram.json").read_bytes()) for line in stream.splitlines())))
if __name__=="__main__":main()
