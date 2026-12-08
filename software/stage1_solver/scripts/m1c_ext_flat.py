"""Exercise the production 5D stencil and eigensolver on the flat finite torus."""
from pathlib import Path
import argparse
import json
import math
import subprocess
from m1c_ext_controls import OUT, write

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--binary",type=Path,required=True)
    parser.add_argument("--output-name",choices=("flat_unit.json","flat_unit_v2.json"),default="flat_unit.json")
    args=parser.parse_args()
    first=json.loads((OUT/"sympy.json").read_text())["free"]
    other=json.loads((OUT/"wolfram.json").read_text())
    if other["kernelMessages"]:raise RuntimeError("unexpected CAS messages")
    diffs=[]
    for a,b in zip(first,other["free"],strict=True):
        if (a["H"],a["m_out"])!=(b["H"],b["m_out"]):raise RuntimeError("CAS geometry")
        diffs.extend(abs(x-y) for x,y in zip(a["sigma"],b["sigma"],strict=True))
    if max(diffs)>1e-12:raise RuntimeError("CAS mismatch")
    ref=next(r["sigma"] for r in first if r["H"]==4 and r["m_out"]==1.87)
    raw=subprocess.check_output([str(args.binary.resolve()),"flat","4","-1.1","1.87"],
                                input="6 0 0 0 0\n",text=True)
    result=json.loads(raw)
    sigma=[m["sigma"] for m in result["modes"]]
    discrepancy=max(abs(x-y) for x,y in zip(sigma,ref,strict=True))
    sine_error=abs(sigma[4]-math.sin(math.pi/4))
    write(args.output_name,dict(result=result,finite_slab_reference=ref,maximum_svd_error=discrepancy,
          cross_engine_maximum=max(diffs),requested_sine_error=sine_error,requested_sine_pass=sine_error<1e-6,
          finite_slab_pass=discrepancy<1e-6))
    if discrepancy>=1e-6:raise RuntimeError("production flat solve differs from finite-slab reference")
    print("finite slab maximum error",discrepancy,"sine prediction error",sine_error)
if __name__=="__main__":main()
