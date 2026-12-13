# Blind read-only audit `audit_probe35_r2`

**Verdict — FAIL. Critical 0 / High 3 / Medium 4 / Low 2.**

The new 5C-3a tachyon and static-star results check out for the stated Weitzenböck action. The decisive failures are elsewhere. Two matrix exclusions exceed their derivations, and the offline validator returns `(True, True)` for evidence that contradicts the probe’s own evolution equations.

All three supplied SHA-256 hashes match. The committed Probe 23 and Probe 26 reference blobs also match checkout `0941698bc0f2ed912c7c92018027abccdf505512`. No repository files were changed and no commit was made.

## Round 1 dispositions

Severity below refers to the remaining defect in v2. The three additional findings are counted separately.

| ID | Status | Independent result |
|---|---|---|
| H1 | **CLOSED** | The factor-of-two error is gone. Both branches use \(F=C_{\rm eff}/(96\pi^2)\) and the same cutoff, \(2.3281308382465925\times10^{19}\) GeV. Heavy-branch \(\beta=4\) absorption is \(3.059672856253495\times10^{-66}\) and \(1.912391947249196\times10^{-67}\). The small discrepancy with the literal Probe 26 reference is recorded below. [Calibration](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:145) |
| H2 | **OPEN · Medium** | \(S=3H^2\) has a finite RHS. The event uses 40 RK4-substep bisections and the residual includes the endpoint. The saved classifications agree with \(J=0\) for the unperturbed turnaround and \(J>0\) for the six branch losses. **Two of seven** saved maxima exceed \(10^{-12}\), reflecting `1.091963962285801e-12` and hot-coarse `1.1065553990685997e-12`. Reconstructing the residual from each final state also exceeds the bound. [Bisection](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:573) · [Reflecting result](/var/projects/toy_physics/research/substructure_gates/results/probe35_3d_stage3_kt5_dynamical_resting_weight_results.json:208) · [Hot-coarse result](/var/projects/toy_physics/research/substructure_gates/results/probe35_3d_stage3_kt5_dynamical_resting_weight_results.json:253) |
| H3 | **OPEN · Medium** | The closure, bath payer and constant-terminal-wind extrapolation are now explicit. The hot-fine and cold deficits at the estimated radiation zero are `0.007466957747033473` and `0.4441766201528515`. Cold valve work is `-0.10609270165499028` there, against `0.0003391746452987642` of outgoing wall flux. The requested **exact event snapshot** is absent. Lines 559–571 linearly interpolate the state and prorate whole-step energy. They also record the crossing before testing whether an earlier \(S=0\) truncates that step. The saved cold deficit supports the quoted **44.4%**. [Event implementation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:557) |
| H4 | **OPEN · High** | On the product metric I recover \(\dot\rho+3H(\rho+p_\parallel)+\partial_wJ=0\) and \(\dot J+3HJ+\partial_wp_w=0\). A closed \(w=-1\) component is conserved, and closed radiation redshifts as \(a^{-4}\). Warping and nonminimal couplings are explicitly open. **G3 still assigns `FAIL_KILLED` from the equation-of-state identity alone.** Constant tension and zero flux satisfy it for any \(a(t)\). A crunch requires the inherited Probe 23 Friedmann law, gravitational projection and preparation. It is conditional on those inputs. [5D identity](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:850) · [G3 predicate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1964) |
| H5 | **OPEN · High** | The coupled equations, the \(b'(q)\sqrt T\) term in \(EL_q\), the sign \(-2F_T=T^{-3/2}>0\) for \(+T^{-1/2}\), and G4 `OPEN_UNTESTED` check out. The exclusion still exceeds these results. A sublinear term can give a nonlinear curvature response, and G5 identifies the inverse background tensor coefficient with a measured weak-field Newton constant without solving a sourced weak-field problem. [Coupled variation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1251) · [G1](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2009) · [G5](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2029) |
| H6 | **CLOSED** | Independent reduction reproduces the generic rank, gauge null vector, all three tachyon cofactors and both sourced 3D static solutions. The result applies to the linear scalar sector on the stated flat rolling background with zero spin connection. Derivation below. [Fourier test](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1440) · [Star equations](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1530) |
| H7 | **OPEN · High** | The original zero-source energy, fabricated NJL witnesses and rebuilt `q_dec_end=1.8` records are rejected. All **120/120** isolated status, basis and evidence-kind mutations are rejected. New records still pass both validation flags, including zero terminal flux for an outgoing perturbed endpoint with nonzero analytic \(\dot q\), impossible cold valve work, and a John `min_H` one thousand times below its endpoint despite \(\dot H<0\) throughout the positive bath. [5A checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2393) · [Valve-work check](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2224) · [John minimum check](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2625) |
| M1 | **CLOSED** | Independent gap roots and differentiation of \(F^{-1}(2\omega+4)/(2\omega+3)\) give light-branch drifts of `2.53e-11` and `7.83e-11` yr\(^{-1}\) at \(\dot v/v=+H_0\), including \(\omega'(v)\). The Jordan metric-action assumption and heavy/light distinction are explicit. The cited measurements are Cassini \((+2.1\pm2.3)10^{-5}\) and LLR \((+7.1\pm7.6)10^{-14}\) yr\(^{-1}\). [Cavendish calculation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1008) · [Cassini](https://www.nature.com/articles/nature01997) · [LLR](https://research.uni-hannover.de/en/publications/relativistic-tests-with-lunar-laser-ranging/) |
| M2 | **CLOSED** | The cubic vacuum ceiling is \(8+6\sqrt2\). Radiation gives \(8+\sqrt{72+16\Omega_r}\). At \(x=17,\Omega_r=1\), the scalar speed squared is still \(1/189>0\). Pure \(G_3\propto X^n,\ c_2=0\) gives the stated fixed-fraction \(q_{\rm dec}\to6n+2\), hence **5** at \(n=1/2\). The hot/cold KGB endpoint Higgs kinetic fractions are `4.466575055410789e-09` and `6.428480245840326e-09`. [Limits](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1651) |
| M3 | **CLOSED** | At matched \(L_w=1.5\), first arrival is \(0.75\). The fine Sommerfeld run transmits `0.06719518803511702`, or **92.6294%**. Independent integration of the retarded analytic wall flux gives **92.6400%**. Reflection gives zero transmission and grid echo `1.25626423873393`, consistent with the continuum peak `1.2648834`. The independent endpoint \(q(t)\) error is `7.993605777301127e-15`. [Boundary flux](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:507) |
| M4 | **OPEN · Medium** | With the pinned source present, the zero digest, standalone false scope claim and original three stubs are rejected. Appending “All gravitational theories are excluded.” to the accepted scope still gives `(True, True)`. Dictionaries padded with the expected counts and `None` values give `(True, False)`, certifying execution. Simulating an unavailable source path also admits the zero digest. [Scope tokens](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2798) · [Execution structure](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2816) · [Digest comparison](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2845) |
| M5 | **CLOSED** | Substituting a 401-digit integer into each of **423/423** numeric leaves separately returned `(False, False)` with zero exceptions from `validate_results_dict`. Direct calls to the matrix builder and formatter can still raise `OverflowError` on such rejected input. [Finite-number check](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:254) |
| M6 | **CLOSED** | `t_neg_rad=None` renders as `none` and the matrix builds. Flipping one proof flag per module produced `4/5`, `3/4`, `15/16`. A separate literal in the NJL report remains below. [Formatter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2904) |
| L1 | **CLOSED** | The joined ramp is \(C^1\), with second derivative jumping from 0 to 300. The saved report prints the actual `120→240` refinement and the measured perturbed time `1.79763`. [Ramp](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:453) · [Report](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2925) |

## Independent physics checks

**5C-3a Fourier system.** Write \(s=\dot s_0\ne0\), \(K=c_Ks^3/3\), \(m=M2\). I expanded the action using \(U=\Phi+i\omega\delta s/s\) and \(V=B-ik\delta s/s\). If \(R\) maps the five original amplitudes to \((U,\Psi,V,b)\), the full matrix is \(R^\dagger D R\), where stars denote Hermitian conjugates for real \(\omega,k\).

\[
D=\begin{pmatrix}
0&-2mk^2-9iK\omega&-iKk&2iKk\\
*&2m(k^2-3\omega^2)&-2m\omega k+2iKk&2iKk\\
*&*&0&0\\
*&*&0&0
\end{pmatrix}.
\]

This gives zero \(b^2\) and the time-diffeomorphism null vector \((-i\omega/s,0,ik/s,0,1)\). For \(k>0\) and nonzero coupling, deleting \(\Phi,B,\delta s\) respectively gives the common determinant factor
\[
4K^2k^4(4m^2\omega^2+9K^2)
\]
times \(\omega^2/s^2,\ k^2/s^2,\ 1\). Thus the generic rank is four and all three admissible gauges yield \(\omega^2=-c_K^2s^6/(4m^2)\). The extra zero at \(\omega=0\) in the lapse gauge is a gauge-fixing degeneracy.

**5C-3a star.** The free-boost variation gives \(\nabla(\Phi+\Psi)=0\), and the scalar variation gives \(\Delta(\Phi-2\Psi)=0\). With a regular interior, no surface layer and decay at infinity, the matched potentials vanish. The source instead gives \(\nabla\cdot\mathbf b=\rho/(c_Ks^3)\) and \(\Delta\delta s=\rho/(c_Ks^2)\). Freezing the boost **before variation** gives \(\Delta\Phi=2\rho/(3m)\), \(\Delta\Psi=\rho/(3m)\). Their exterior monopoles give \(\gamma=1/2\), **21,740.04348** Cassini uncertainties from the measured mean.

**5C-1 counterexample to the inference.** Take \(F=\mu q+(q-1)^2/2-T/2-T^{1/4}\). The stationary equation gives \(q=1\). Substitution of \(T=\epsilon^4\) into the lapse equation gives \(V_h=(\epsilon^4-\epsilon)/2\), so a small negative load admits \(T\sim16V_h^4\) with \(-2F_T=1+1/(2\epsilon^3)>0\). This establishes a suppressed, nonlinear background response. Its solar-system force law remains open. For the separate \(+T^{-1/2}\) example, the lapse contribution itself is \(2/\sqrt T\), which diverges at zero for a finite uncompensated load.

## Additional findings

| Severity | Finding |
|---|---|
| **Medium** | **One negative bath earns a positivity pass.** The 5A-2 G2 predicate requires *both* minima to be negative to fail. A positive hot minimum and the saved negative cold minimum produce `PASS_LIVE`, with basis text still claiming both drained. The fixed expected-status table rejects that changed record downstream, but the matrix builder assigns the wrong scientific verdict. [Line 1931](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1931) |
| **Low** | **The “exact committed” cutoff comment gives a different number from the code.** Probe 26 saved `9.559698927763987`. Probe 35 computes `9.559698928481179` by replacing the measured grain weight `16.00000000155562` with its analytic value 16. Both round to the requested GeV cutoff. [Line 150](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:150) · [Probe 26 handoff](/var/projects/toy_physics/research/substructure_gates/results/probe26_3d_stage3_grain_tegr_origin_results.json:382) |
| **Low** | **Stdout hard-codes both additive gap shifts.** Setting the N9 witness to `0.125` still prints `add dv=0`. The module validator rejects the witness, but `main()` also formats failed reports. [Line 2932](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2932) |

### Read-only reproductions

Run from the repository root. Each `load()` starts with the pinned JSON.

```bash
python3 -IB - <<'PY'
import json, runpy
from pathlib import Path
p = runpy.run_path(str(next(Path("research/substructure_gates/utils").glob("probe_3d_stage3_kt5_*.py"))))
def load():
    d = json.loads(p["RESULTS_JSON"].read_bytes())
    return d, *d["modules"].values()
v = p["validate_results_dict"]
d,a,b,c = load()
print([(n,j["max_friedmann_resid"]) for n,j in a["cases"].items() if j["max_friedmann_resid"] >= 1e-12])
print(b["p26_calibration"]["lam_grain_over_Mpl_red"])
a["cases"]["5A1_sommerfeld_pert_fine"].update(J_bulk_end=0, dP_b_end=0, v_w_end=0)
print(v(d))  # (True, True)
d,a,b,c = load()
a["cases"]["5A2_dc_wind_cold"]["E_valve_work_at_t_neg"] = -0.35
c["cases"]["5C2_john_hot"]["min_H"] = c["cases"]["5C2_john_hot"]["H_end"]/1000
c["scope_notes"]["what_probe35_proves"] += " All gravitational theories are excluded."
print(v(d))  # (True, True), also for each edit separately
d,a,b,c = load()
a["cases"]["5A2_dc_wind_hot_fine"]["min_rho_r"] = 0.01
mat = p["_build_p35c_matrix"](a,b,c["sympy"],c["cases"])
print(mat["5A2_steady_wind_dc"]["G2_Energy_Positivity"]["status"])  # PASS_LIVE
b["N9_branch"]["dv_additive"] = 0.125
print(next(s for s in p["format_stdout_report"](d).splitlines() if "N_chi=9 " in s))
PY
```

**Execution boundary.** The AST contains **0 asserts and 0 direct RNG calls**. Import, offline validation and stdout replay produced **0 warnings** under both `python3` and `python3 -IB`. Both reproduced all **2,483 stdout bytes**. The existing guarded `python3 -I` production run also exited 0 with empty stderr and byte-identical stdout. Fresh end-to-end warning counts under the two requested invocations remain unverified because the prescribed guard needs a writable run directory and access to the systemd user bus. [Guarded run outcome](/var/projects/toy_physics/_scratch/s11c/probe35_v2_run4/outcome.json) · [Saved stdout](/var/projects/toy_physics/research/substructure_gates/results/probe35_3d_stage3_kt5_dynamical_resting_weight_stdout.txt)