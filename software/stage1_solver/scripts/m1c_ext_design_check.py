"""Independent design checks, including the finite-torus Wilson correction to the sine target."""
import math
import numpy as np
import sympy as sp
from m1c_ext_controls import OUT,window,write
from m1c_ext_worker import manifest_rows,read_json,require,line_minimum

def main():
    C=sp.MatrixSymbol("C",24,24);s=sp.Symbol("s",real=True)
    I=sp.Identity(24);D=sp.BlockMatrix([[C,sp.I*s*I],[sp.I*s*I,sp.Adjoint(C)]])
    squared=sp.block_collapse(sp.Adjoint(D)*D)
    require(squared.blocks[0,1]==sp.ZeroMatrix(24,24) and squared.blocks[1,0]==sp.ZeroMatrix(24,24),"spin off-diagonals")
    require(squared.blocks[0,0]==sp.Adjoint(C)*C+s**2*I and squared.blocks[1,1]==C*sp.Adjoint(C)+s**2*I,"spin diagonal")
    registry=manifest_rows(OUT/"shards.json")
    mf={(r["snapshot"],r["m_in"]):r for r in read_json(OUT/"meanfield.json")}
    src=read_json(OUT/"sources.json")
    independent=0.
    for row in registry:
        p=mf[row["snapshot"],row["m_in"]]["p_MF"]
        wrap=src[row["snapshot"]]["wrapping_loops"]
        js=range(-11,0) if row["side"]=="left" else range(1,12)
        for mu in range(4):
            z=sum(p[j%24]*complex(*wrap[j%24][mu]) for j in js)
            independent=max(independent,abs(math.atan2(z.imag,z.real)/8-row["theta_leaf"][mu]))
    require(independent<1e-13,"leaflet twist reproduction")
    free=read_json(OUT/"sympy.json")["free"];wolfram=read_json(OUT/"wolfram.json")["free"]
    branches=[]
    for a,b in zip(free,wolfram,strict=True):
        require((a["H"],a["m_out"])==(b["H"],b["m_out"]),"free-case pairing")
        mismatch=max(abs(x-y) for x,y in zip(a["sigma"],b["sigma"],strict=True))
        require(mismatch<1e-12,"free-slab independent engines")
        mass=a["m_out"]-(a["m_out"]+1.1)*window(a["H"])
        pos=mass[mass>0]
        branches.append(dict(**a,maximum_CAS_difference=mismatch,positive_mass_layers=len(pos),
            exterior_zero_energy_transfer=float(np.exp(-np.sum(np.log1p(pos)))),sine_pass_at_1e_6=abs(a["difference_from_sine"])<1e-6))
    # Test the actual bounded line-search routine with an internal quadratic and both endpoint minima.
    tests=[]
    for target in (-.12,-.0313,.0,.0267,.12):
        def solver(theta,k):
            val=math.sqrt(.022**2+(theta[2]-target)**2)
            return dict(theta=theta,n_matvecs=1,wall_sec=0.,plaquette_drift=0.,adjoint_error=0.,
                     modes=[dict(sigma=x,left_residual=0.,rel_residual=0.) for x in (val,val+.001)])
        from m1c_ext_worker import compact
        point=[0.]*4
        sel,step=line_minimum(solver,point,compact(solver(point,2)),2)
        optimal=max(-.08,min(.08,target))
        require(abs(sel["theta"][2]-optimal)<=5e-4,"line minimum")
        require(step["bracket"][1]-step["bracket"][0]<=5e-4,"terminal interval")
        tests.append(dict(unconstrained=target,best=sel["theta"][2],bracket=step["bracket"]))
    write("design_checks.json",dict(block_normal_operator=str(squared),finite_free_controls=branches,
          independent_leaf_twist_max=independent,brent_controls=tests,geometry_count=len(src),mass_cases=len(mf),
          shards=len(registry),minimization=sum(r["run_twist_min"] for r in registry),dispersion=sum(r["run_dispersion"] for r in registry)))
if __name__=="__main__":main()
