# Pass 4 analytic results

Completed author-written post-baseline verification, not independent scientific
review. The centrally guarded paired run completed with **40/40 matching zero
symbolic residuals** and both child processes exited zero. The preceding 116
checks remain a separate unchanged layer; the combined author-written inventory
is 156. `verification_summary.json` records the source/configuration hashes and
checks. The analytic reducer also completed, with 30 scalar records and four
explicit comparison rows in `analytic_results.json`. No PDE was run here.

## Slab-specific critical-layer benchmark

The causal connection formula and power normalization are derived in
`FORMULAE.md`. The scalar root is a sharp lossless even branch with positive
energy and forward power. For unit face amplitude, the stored values are:

| Quantity | Display | Selector in `analytic_results.json` |
|---|---:|---|
| Nominal angular frequency | 0.00078125 | `/values/sharp_omega/full_precision_literal` |
| Longitudinal wavenumber | 0.0016149996976392627 | `/values/sharp_k/full_precision_literal` |
| Bulk decay exponent | 0.022128460653610203 | `/values/sharp_beta/full_precision_literal` |
| Face traction amplitude | 0.00011091960227373536 | `/values/sharp_normal_traction/full_precision_literal` |
| Forward guided power | 0.00010064538810952312 | `/values/sharp_guided_power/full_precision_literal` |
| Positive line energy | 0.00020857124850160944 | `/values/sharp_line_energy/full_precision_literal` |
| Energy velocity | 0.48254679795305768 | `/values/sharp_energy_velocity/full_precision_literal` |
| Quintic critical coordinate | 0.93486895913414257 | `/values/critical_profile_s/full_precision_literal` |

All dimensional quantities are in the separately normalized optical test units.
The root residual is `-5.060255012750651...e-80`; the microscopic energy/equipartition
residual is zero at the stored arithmetic precision. These are numerical root
checks, not physical evidence for the material law.

For two faces, `alpha=pi omega |J|^2/(2 |M'| P)`. The distance used is the
actual configuration's `x_detector-x_start=217544.79517242469`. The following
side-by-side values are **not a fit and not an absorption measurement**:

| Total graded width | Conditional `alpha*d` | Finite-window `-log(T_detector)/2` | `ell/H` | `beta*ell` |
|---:|---:|---:|---:|---:|
| 4 | 0.58536326014815749 | 1.1447369352422477 | 0.05 | 0.088513842614440814 |
| 8 | 1.1707265202963150 | 1.1164344824668655 | 0.10 | 0.17702768522888163 |
| 16 | 2.3414530405926300 | 2.1947055146878330 | 0.20 | 0.35405537045776325 |
| 32 | 4.6829060811852599 | 6.4588599093830949 | 0.40 | 0.70811074091552651 |

These select `/values/width_<ell>_conditional_alpha_distance/full_precision_literal`
and `/values/width_<ell>_throughput_log/full_precision_literal`. Full comparison
metadata and domain diagnostics select `/critical_layer_comparison/0` through
`/critical_layer_comparison/3`; each row gives its exact input selectors and hash.
The additional local attenuation measures `alpha/k` are approximately 0.0016661,
0.0033322, 0.0066644, and 0.0133289, respectively.

The continuum coefficient is linear in width for this *fixed frequency and
profile shape*. That conditional statement survives. It does not establish that
the finite Cartesian detector fractions measure continuum damping: the
simulations evolve conservative discrete eigenmodes, average the profile over
control intervals, and use branches with different group velocities. The
coincidence of the width-8 and width-16 throughput transforms with the benchmark
is therefore insufficient evidence for absorption. Width 4 visibly differs, and
width 32 has `ell/H=0.4` and `beta ell≈0.708`, outside a convincing thin-layer
limit. In addition, the width-32 uniform final right-region energy fraction is
about 0.973, so its small detector fraction cannot be called upstream trapping.
The causal limiting-absorption law describes coherent-mode power transfer only
after its additional continuum and limiting assumptions are supplied.

## Gaussian-tail check

With the frozen initial `d=20`, `c=1`, and `sigma1=sigma2=1.5`, the specified
Gaussian envelope gives a time-10/time-5 ratio
`1076137.59604004306289975378045185898999059851477314909605139`.
The exact ratio of the two recorded maximum-force/comparator floors is
`1098188.54944751784261048090645691307989333400851022214479212`.
Their relative difference is
`0.0204908308088274095423212380850688574265941026992756137859366`,
or **2.04908%**, slightly greater than 2%.

Selectors are `/values/Gaussian_tail_predicted_ratio/full_precision_literal`,
`/values/Gaussian_tail_measured_floor_ratio/full_precision_literal`, and
`/values/Gaussian_tail_relative_ratio_difference/full_precision_literal`.
Input floor selectors are explicitly recorded; the maxima occur at the window
endpoints. This is a two-point asymptotic compatibility check. It neither fixes
the absolute amplitude nor establishes the exact retarded force envelope.

## Conditional chiral length bound

Toma's specified historical Eq. (3), `|xi|<2e-15`, and the nonreduced Planck
convention give `|lambda|<4e-15 ell_Pl`. With the recorded standard constants:

```
ell_Pl = 1.61625502442370528650004769724931415691749859007987646356856e-35 m
|lambda| < 6.46502009769482114600019078899725662766999436031950585427425e-50 m
```

Use `/values/Planck_length_m/full_precision_literal`,
`/values/chiral_lambda_bound_m/full_precision_literal`, and
`/values/chiral_lambda_bound_in_Planck_lengths/full_precision_literal`.
The meaningful displayed bound is approximately `6.5e-50 m`, conditional on the
physical-photon identification and the source assumptions in
`LITERATURE_NOTES.md`. Each helicity frequency shift is `±v lambda k^2/2`; the
full splitting is `v lambda k^2`. No microscopic chirality overlap or photon
quantization is derived.

## Source identity

The analytic source hash is
`37a3212199c08e360fdf1afca1d9e52edd2d5bacda86a41818cee7d1dceb7afa`;
its configuration hash is
`ebaa5caf607a1b37201e5d3a07ee5b691584fe2a2c1debd79011053888008976`.
Stored 60-digit literals preserve arithmetic, not experimental accuracy. Ordinary
reproduction reads these completed records without repeating either root or CAS.
