"""Survey the finite-lifetime positivity boundary using separately evolved exchange."""
from pathlib import Path
import json, subprocess, tempfile
import numpy as np
from scipy.special import jn_zeros
from common import ROOT,guard,write,require

def main():
    guard()
    rates=sorted(set([float(f"{v:.12g}") for v in np.logspace(-4,8,49)]+[.65,.75,.8,.85,.87,.88,.89,.9,.92,.95,1.05,1.10,1.14,1.16,1.17,1.18,1.19,1.20,1.23,1.27,1.35,1.48]))
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"scan"
        subprocess.run(["g++","-std=gnu++17","-O2","-ffp-contract=off",str(ROOT/"scan.cpp"),"-lquadmath","-o",exe],check=True)
        data=[]
        with (ROOT/"results/scan.jsonl").open("w") as out:
            for n in (4,3):
                cache={}
                def probe(eta):
                    eta=float(f"{eta:.13g}")
                    if eta in cache:return cache[eta]
                    def run(tol):
                        v=subprocess.check_output([exe,str(n),str(eta),tol],text=True).split()
                        return dict(lo=float(v[0]),hi=float(v[1]),crunch=v[2]=="1",turn=float(v[3]),end=float(v[4]),tail_relative=float(v[5]),mantissa=int(v[6]))
                    near=abs(eta-resonance)<.012
                    a=run("2e-21" if near else "2e-12");b=run("2e-25" if near else "2.5e-13")
                    mid=(b["lo"]+b["hi"])/2
                    row=dict(n=n,eta=eta,root=mid,coarse=a,fine=b,relative_change=abs((a["lo"]+a["hi"])/(2*mid)-1))
                    out.write(json.dumps(row,allow_nan=False)+"\n");out.flush()
                    cache[eta]=row
                    return row
                resonance=n*np.sqrt(.5)/jn_zeros(0,1)[0]
                for rate in rates:probe(rate)
                # Resolve both flanks without treating a sample at a rounded Bessel
                # zero as the height of a finite peak.
                for delta in (.006,.002,.0006,.0002,.00006):
                    for side in (-1,1):probe(resonance+side*delta)
                data.append(max(cache.values(),key=lambda row:row["root"]))
        write(ROOT/"results/peaks.json",data)
if __name__=="__main__":main()
