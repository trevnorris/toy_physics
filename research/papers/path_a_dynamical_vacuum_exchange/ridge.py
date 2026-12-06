"""Locate both sides of the positivity failure at fixed large bath preparation."""
import subprocess,tempfile
from pathlib import Path
from math import sqrt
from scipy.special import jn_zeros
from common import ROOT,guard,write,require
def main():
    guard()
    out=[]
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"shoot"
        subprocess.run(["g++","-std=gnu++17","-O2","-ffp-contract=off",str(ROOT/"scan.cpp"),"-lquadmath","-o",exe],check=True)
        for n in (3,4):
            center=n*sqrt(.5)/jn_zeros(0,1)[0]
            for fraction in (1e6,1e10,1e14,1e18):
                def passes(rate):
                    return subprocess.check_output([exe,str(n),repr(float(rate)),repr(fraction),"2e-26"],text=True).split()[0]=="1"
                central=passes(center)
                row=dict(n=n,f=fraction,limiting_rate=center,center_positive=central)
                if not central:
                    for side,key in ((-1,"left"),(1,"right")):
                        inside=center;outside=center+side*.2
                        require(passes(outside),"failed endpoint away from ridge")
                        while abs(outside-inside)>2e-12:
                            mid=(outside+inside)/2
                            if passes(mid):outside=mid
                            else:inside=mid
                        row[key]=sorted([inside,outside])
                out.append(row)
    write(ROOT/"results/ridge.json",out)
if __name__=="__main__":main()
