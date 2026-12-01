# Pass 4 formulas, assumptions, and limits

These are author-written calculations for the stipulated effective laws, not an
independent review or a microscopic completion. Harmonic amplitudes use
`exp(i k x - i omega t)`. Let `u(w)` be one scalar transverse amplitude and
`J=M u'` its normal traction. Eliminating the live internal reference at fixed
real frequency gives

```
(M u')' + (rho omega^2 - k^2 M) u = 0,
M/C = (1-f-r^2)/(1-r^2),  r=omega/omega0.
```

## Simple normal zero and conditional thin-layer attenuation

At a simple zero, write `M=a y-i eta`, `eta>0`, and take the passive causal
limiting-absorption prescription `eta -> 0+` after forming the driven response.
The singular part is `u'=Jc/M`. Its distributional connection formula is

```
[u] = i pi Jc/|a|,        [J]=0,
F_w = (omega/2) Im(u* J),
F_w(+) - F_w(-) = -pi omega |Jc|^2/(2 |a|).
```

The real principal-part change is separate. For two equivalent faces the guided
power transferred out of the coherent mode per unit propagation length is
`D=pi omega |Jc|^2/|a|`. For a valid isolated sharp-guide reference branch with
positive forward guided power `P`, amplitude attenuation is `alpha=D/(2P)`;
the energy decay rate is `Gamma=D/Eline`. Thus a fully transmitted, single-mode,
stationary measurement over distance `d` would give `-log(T)/2=alpha d`.

This prescription is an additional limiting assumption. The finite Cartesian
midpoint systems are conservative and have discrete spectra. They can redistribute
energy and exhibit recurrence, and their finite-time detector throughput can be
small because of launch-mode selection, group delay, region placement or modal
interference. No nonzero loss coefficient is inserted into those simulations.
Their `-log(T)/2` is only a throughput transform, not a measurement of `alpha d`.
In particular the width-32 uniform field ends predominantly in the right spatial
region, so low detector throughput is not equivalent to upstream trapping.

The benchmark uses the unperturbed even sharp-guide branch, normalized to unit
field at each face. Put `h=H/2`, `q^2=k^2-rho_s omega^2/C`,
`M_b=-C I omega^2/(C-I omega^2)`, and
`beta^2=k^2-rho_b omega^2/M_b`. Then

```
u_s=cosh(q w)/cosh(q h),  u_b=exp[-beta(|w|-h)],
C q tanh(q h) = -M_b beta,
Jc=C q tanh(q h),
A_s=integral_s u^2= h sech(qh)^2+tanh(qh)/q,
B_s=integral_s (u')^2= q tanh(qh)-q^2 h sech(qh)^2,
A_b=1/beta,  B_b=beta,
P=omega k (C A_s + M_b A_b)/2.
```

With `R_theta=C/(C-I omega^2)`, the positive microscopic time-average energy is

```
Eline = [rho_s omega^2 A_s+C(k^2 A_s+B_s)
        +rho_b omega^2 A_b
        +(I omega^2 R_theta^2+C(1-R_theta)^2)(k^2 A_b+B_b)]/4.
```

The low-frequency limit gives `L=sqrt(rho_b I)`, `Dmass=rho_s H+2L`,
`v0^2=CH/Dmass`, `Jc=L omega^2`, `Eline=Dmass omega^2/2`, and
`alpha=pi L^2 omega^3/(|a| Dmass v0)`. This rate is specific to the present
scalar slab and is not the cylindrical MHD kink damping coefficient.

For the tested quintic continuous profile, `f=F(s)=6s^5-15s^4+10s^3` on
`0<s<1`, `s=y/ell+1/2`, the critical point solves `F(s*)=1-r^2` and
`|a|=C F'(s*)/[ell(1-r^2)]`. The finite-width Cartesian fractions are interval
averages of this profile and do not reproduce this pointwise gradient exactly.
The reducer reports `ell/H`, `beta ell`, `q ell`, and `alpha/k`; none establishes
a thin-boundary domain by a target-value assertion. Smallness of these parameters,
isolation of the branch, and valid coherent-power normalization are required
before interpreting the coefficient as a quantitative prediction.

## Shared pole: bounded field is insufficient to infer weak absorption

If the same pole occurs in normal and tangential moduli, `M=a/y`, the local ODE is
`u''-u'/y-k^2 u+(rho omega^2/a)y u=0`. The bounded solution begins

```
u=Uc[1+(k^2/2)y^2 log|y|-(rho omega^2/(3a))y^3+...]+B y^2,
J=a Uc k^2 log|y|+O(1).
```

The positive coefficient of the logarithmic field term is verified. A bounded
field has a logarithmic traction; this asymptotic form alone does not prove a
relative `(k ell)^2` attenuation suppression. Under the separate passive-pole
prescription `Im M=-pi |a| delta(y)`, the tangential contribution is
`pi omega |a| k^2 |Uc|^2/2`. A comparison with the zero requires pole residue,
zero slope, global traction and the same guided-power normalization. This is an
open constitutive route, not an established cure.

## Gravity, tails and chirality

`Qd(v)/Qd(0)=sqrt(1-v^2/c^2)` gives
`Delta Qd/Qd(0)=kappa K/(Mc^2)` with `kappa=-1`, `K=Mv^2/2`.
Relative to an energy-like `kappa=+1`, the internal-kinetic anomaly is
`-2 Delta Kint/(Mc^2)` unless the complete supporting stresses also source.
This kinetic coefficient differs from a static electromagnetic-binding deficit
`delta_EM`. Radius-independent leading interbody Coulomb energy has a nonzero
inertial contribution but no leading drain-radius source in the tested coupling.

For a stationary isolated conserved total stress-energy tensor with sufficiently
decaying boundary terms, the Laue identity gives `integral T^{ij}=0`. Its
integrated trace therefore equals the rest energy. Coupling the scalar to the
complete trace can restore stationary composite universality, as in Nordstrom
gravity; that possibility is not a demonstrated constitutive completion here.
It does not turn a scalar into a tensor, and a conformal metric leaves null paths
unbent. The optical-thickness/metric coupling remains an independent obligation.

The sign convention above means the positive scalar source is minus the
integrated trace for metric `(-+++)`. If the integrated spatial stress is
`S=-R E'(R)`, the assigned inertial combination is `E+S/3=E-R E'/3`, whereas
the scalar trace source is `E-S=E+R E'`. These are distinct off equilibrium.
They both equal `E` at complete stationary closure `S=0`. The inertia identity
alone is therefore not a universal scalar source law, and partial-sector
stresses cannot establish a Laue theorem for the full medium.
The simple integrated-trace observation is a stationary weak/external-field
argument. Nordstrom's complete nonlinear theory has its own specified matter
trace coupling and conserved matter-plus-scalar stress; its exact self-gravitating
mass equality is not derived by substituting the preceding flat-space formula.

The Gaussian envelope `exp[-(d-ct)^2/(2(sigma1^2+sigma2^2))]` supplies a ratio
check at two pre-crossing times only. It is not a derived exact force envelope:
retarded prefactors, source motion, comparator normalization and periodic fields
are omitted. Gaussian tails permit an arbitrarily early causal response.

For `omega_±^2=v^2 k^2(1±lambda k)`, each frequency shift is
`±v lambda k^2/2`; full helicity splitting is `v lambda k^2`. Identifying
`v=c` and these classical waves with the physical photon dispersion used by
Toma et al. gives `lambda=2 xi ell_Pl`, with
`ell_Pl=sqrt(hbar G/c^3)` and the nonreduced Planck mass. Their conditional
`|xi|<2e-15` implies `|lambda|<4e-15 ell_Pl`, about `6.46e-50 m` with the
specified standard constants. No photon quantization is added to the PDEs.
