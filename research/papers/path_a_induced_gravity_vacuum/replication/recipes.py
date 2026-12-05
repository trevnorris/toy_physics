"""Reader commands. Paths are relative to a new execution tree for each request."""
from pathlib import PurePosixPath

TOOLS = "software/stage1_solver/tools/"
MEAS = "research/pde_ledger_v3/_measurements/"
PREFIX = {"A1":"path_a_stage1_a1","A2":"path_a_stage2_a2","A3a":"path_a_stage3_a3a","A3b":"path_a_stage3_a3b"}
PINS = {"A1":"276c43ad0232b651320075a1adbc07dbc217f2cd","A2":"5e27d1d203c6c852937c25a1ee7c367474e8a203",
        "A3a":"6fd552fb86eb95f0fe6a75208c0d1529919185f3","A3b":"2dfc18470a78ed4efae8b4a4350295ae62956046"}
RECIPES = {}
def data(stage,name):
    return MEAS+PREFIX[stage]+"_data/"+(PREFIX[stage]+"_" if stage.startswith("A3") else "")+name
def tool(stage,name):
    return TOOLS+PREFIX[stage]+"_"+name
def define(name,module,stage,source,args,output,inputs=(),needs=()):
    RECIPES[name]=dict(module=module,stage=stage,source=tool(stage,source),args=args,output=output,inputs=list(inputs),needs=list(needs))

E2=MEAS+"paper4_stage1e_heat_kernel.json"
PROFILE=MEAS+"path_b_stage1_b1_data/neutral_up.json.gz"
SPEC=data("A1","r3_spectrum.json")
MONO=data("A1","euclidean_monotonicity.json")
A2SOURCE=data("A2","sources.jsonl")
A1CONFIG=tool("A1","parent_config.json")
A2CONFIG=tool("A2","config.json")
PROJCONFIG=tool("A2","projection_config.json")

def simple(name,module,stage,source,inputs=()):
    dest="results/"+name+(".jsonl" if stage!="A1" else ".json")
    define(name,module,stage,source,[dest],dest,inputs)

define("covariant-bv","I","A1","bv.py",["--local-reference",E2,"--output",data("A1","bv_sympy.json")],data("A1","bv_sympy.json"),[E2])
simple("covariant-bv-wl","I","A1","bv_clean.wl")
define("flat-tensor","I","A1","flat_polarization.py",["--bv",data("A1","bv_sympy.json"),"--output","results/tensor.json"],"results/tensor.json",needs=["covariant-bv"])
simple("flat-tensor-wl","I","A1","flat_polarization.wl")
define("sharp-sequence","I","A1","sharp_retarded_obstruction.py",["--output","results/sequence.json"],"results/sequence.json")
define("sharp-families","I","A1","sharp_all_domains.py",[],data("A1","sharp_all_domains.json"),[data("A1","r3_brackets_eps"+e+".json") for e in ("0p1","0p01","0p001")])

def ledger(name,module,stage,source,tag,args=(),inputs=(),needs=()):
    define(name,module,stage,source,list(args),data(stage,tag+".jsonl"),inputs,needs)
ledger("scalaron-onset","I","A3a","gap_critical.py","gap_critical",inputs=[SPEC])
simple("off-axis-wl","I","A3a","checks_clean.wl",[SPEC])
simple("window-wl","II","A3a","window.wl",[MONO])
ledger("euclidean-mixtures","II","A3a","axis.py","axis_composite",["composite"])
ledger("global-contour","II","A3a","global.py","composite_global",needs=["euclidean-mixtures"])
for pop in ("PathB","Mix1","Mix2"):
    for n in (2,3):
        for calc in ("transition","response"):
            name=f"{calc}-{pop}-{n}"
            ledger(name,"II","A3a",calc+".py",calc+"_"+pop+str(n),[pop,str(n)],inputs=[data("A3a","composite_global.jsonl")])

define("rigid-stieltjes","III","A1","r3_scalar_stieltjes.py",[],data("A1","r3_scalar_stieltjes.json"),
       [data("A1","r3_real_circles8192_eps"+e+".json") for e in ("0p1","0p01","0p001")])
args=["--brackets",data("A1","r3_interval_serialized8192_eps0p1.json"),"--audit",data("A1","r3_closed_input_audit8192_eps0p1.json"),
      "--mesh","8192","--candidate",data("A1","r3_pole_contour_eps0p1_s0_fr_n5.json"),"--output","results/rigid-pole.json"]
define("rigid-trace-disk","III","A1","r3_pole_refined.py",args,args[-1],[args[1],args[3],args[7]])
define("rigid-cut","III","A1","r3_scalar_cut_response.py",["--mesh","32768","--output","results/rigid-cut.json"],"results/rigid-cut.json",[data("A1","r3_smooth_grid_eps0p1.json")])
simple("rigid-active-gap-wl","III","A3a","fem_winding.wl",[SPEC])
ledger("rigid-active-gap","III","A3a","trace_bound.py","trace_bound",inputs=[SPEC])
simple("well-uv-wl","III","A3a","asymptotics.wl")
ledger("well-uv","III","A3a","asymptotics.py","asymptotics")
for group,parts in [("bilayer",("0p1","0p01")),("PT",("1","2","3")),("heavy",("0","m1d2","1d12","1d6"))]:
    mod="I" if group=="heavy" else "III"
    for n in ((2,) if group=="PT" else (2,3)):
        for part in parts:
            ledger(f"box-{group}-{n}-{part}",mod,"A3a","fast_census.py",f"census_{group}{n}_{part}",[group,str(n),part],inputs=[SPEC] if group=="bilayer" else [])
define("portal-vertices","III","A1","portal_algebra.py",["--output","results/portal.json"],"results/portal.json")
for sector,masses in (("P1",("0",)),("P2",("0","0.1","1","10"))):
    for mass in masses:
        key=f"portal-{sector}-{mass}";dest="results/"+key+".json"
        define(key,"III","A1","portal_numeric.py",["--input",A1CONFIG,"--algebra","results/portal.json","--portal",sector,"--mass",mass,"--output",dest],dest,[A1CONFIG],["portal-vertices"])

for module,stage,stems in [("IV","A2",["parents","stationary","covariance","flrw_perturbations"]),("V","A2",["projected_identities","response","v2b_geodesic_lock"])]:
    for stem in stems:
        for ext in ("py","wl"):
            simple(stage+"-"+stem+"-"+ext,module,stage,stem+"."+ext)
for mod,stem,tag in [("IV","symbolic","sympy"),("IV","controls","controls_sympy"),("V","metric","metric_sympy"),("V","boundary","boundary_sympy"),("V","sign_controls","sign_controls_sympy")]:
    inp=[A2SOURCE] if stem=="controls" else []
    ledger("A3b-"+stem+"-py",mod,"A3b",stem+".py",tag,inputs=inp)
    simple("A3b-"+stem+"-wl",mod,"A3b",stem+".wl",inp+([data("A3b","signs.jsonl")] if stem=="sign_controls" else []))
define("ordinary-flrw","IV","A2","cosmology.py",[data("A2","common_flrw.jsonl"),"common"],data("A2","common_flrw.jsonl"),[A2CONFIG])
define("invariant-flrw","IV","A2","invariant.py",[data("A2","invariant_flrw.jsonl")],data("A2","invariant_flrw.jsonl"),[A2CONFIG])
define("projection-flrw","V","A2","projection.py",[str(PurePosixPath(A2SOURCE).parent),data("A2","projection.jsonl"),PROJCONFIG],data("A2","projection.jsonl"),[PROJCONFIG,A2CONFIG],["ordinary-flrw","invariant-flrw"])
define("compact-source","V","A2","sources.py",[A2SOURCE],A2SOURCE,[PROFILE])
ledger("hydrostatic","V","A3b","static.py","static",inputs=[PROFILE],needs=["compact-source"])
for typ in ("shift","phase"):
    for i in range(2):
        tag=f"{typ}{i}";ledger("flux-"+tag,"IV","A3b","flrw.py",tag,[tag])
for typ in ("rad","dust"):
    deps=[]
    for j in range(4):
        tag=f"f1_{typ}{j}";key="bath-"+tag;deps.append(key)
        ledger(key,"V","A3b","flrw.py",tag,[tag])
    ledger("threshold-"+typ,"V","A3b","bath_budget.py","bath_budget_"+typ,[typ],needs=deps)
ledger("bath-signs","V","A3b","signs.py","signs")
define("stieltjes-identity","III","A1","scalar_stieltjes.py",[],data("A1","scalar_stieltjes_sympy.json"))
simple("stieltjes-identity-wl","III","A1","scalar_stieltjes.wl")
ledger("global-action","IV","A3b","audit.py","audit_sympy")
simple("global-action-wl","IV","A3b","audit.wl")
for population in ("PathB","Mix1","Mix2"):
    for order in (2,3):
        ledger(f"zoom-{population}-{order}","II","A3a","fast_census.py",f"census_composite{order}_{population}",["composite",str(order),population])
define("angular-kernel","I","A1","kernel_algebra.py",["--bv",data("A1","bv_sympy.json"),"--output","results/angular.json"],"results/angular.json",needs=["covariant-bv"])
define("smooth-exterior","I","A1","r2_outer.py",["--algebra","results/angular.json","--output",data("A1","r2_outer.json")],data("A1","r2_outer.json"),needs=["angular-kernel"])
for regulator in ("R2a","R2b2","R2b3"):
    for population in ("Pop-S0_m0","Pop-PathB","Pop-Mix1","Pop-Mix2"):
        key=f"smooth-{regulator}-{population}";dest="results/"+key+".json"
        define(key,"I","A1","r2_interval_census_clean.py",["--outer",data("A1","r2_outer.json"),"--output",dest,"--regulator",regulator,"--population",population,"--sheets","physical"],dest,inputs=[data("A1","r2_outer.json")])
define("parent-units","I","A1","parent_audit.py",["--data",str(PurePosixPath(SPEC).parent),"--output","results/units.json"],"results/units.json",
       [data("A1","portal_p2_m"+m+".json") for m in ("0","0p1","1","10")])
simple("parent-units-wl","I","A1","parent_audit.wl")
for pop in ("Pop-D_m0","Pop-D_m0.1","Pop-Mix1","Pop-Mix2"):
    for channel in (0,1):
        key=f"capped-{pop}-{channel}";dest="results/"+key+".json"
        define(key,"III","A1","capped_complex_check.py",["--population",pop,"--channel",str(channel),"--output",dest],dest,
               [data("A1","r3_interval_serialized8192_eps0p1.json"),data("A1","r3_closed_input_audit8192_eps0p1.json")])
define("rigid-bromwich","III","A1","r3_scalar_time_pilot.py",[],data("A1","r3_scalar_time_pilot.json"),[data("A1","r3_smooth_grid_eps0p1.json")])
