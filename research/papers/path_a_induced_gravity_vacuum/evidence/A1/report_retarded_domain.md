# Sharp-cutoff scalar: domain of the requested retarded inverse

Preparation: R1, Pop-S0, mass zero, xi=0, spin 2. Baseline
`73289231ef96283fe8917db301374f5c97aece05`. Put Lambda=c=1 in the
dimensionless argument and factor out h=hbar*c/(32*pi^2). No counterterm or
pole prescription is introduced. This note concerns one required preparation;
the remaining Stage A1 preparations have separate coverage records.

The exact heat form factor gives

\[
K_2(z)/h=\tfrac12\{J_3(-z)-\tfrac12\},\qquad
J_n(q)=\int_1^\infty s^{-n}f(sq)\,ds,
\quad f(u)=\int_0^1 e^{-u\alpha(1-\alpha)}d\alpha.
\]

The proper-time integral defines J_n for positive q. Its continuation is on
the physical sheet, with principal Log(q) and q=-z. Integration of the exact
master ODE yields

\[
(n-\tfrac12)J_n+\tfrac q4J_{n-1}
=f(q)+\frac1{2(n-1)},\quad
J_1=-\gamma-\log q+2+
\frac q6\,{}_2F_2(1,1;2,5/2;-q/4).
\]

Independent Python and Wolfram evaluations locate the first upper-half-plane
zero at

\[
z=8.5292556416360041313427664030460823838773076698
+21.828761596343159991761956492166190751508694699524\,i.
\]

Its residue multiplied by h is
`15.183056237595148396058289224937634927422420470104 - 2.7340111990458834826258456507376130041732531075739 i`.
Logarithmic-derivative contour integrals on rectangles
Re(z) in [-10,40], Im(z) in [1,H] give counts 1, 3, and 6 for H=40,80,160
in both engines. These finite rectangles do not establish a global census.

## An unbounded sequence of physical-sheet zeros

For z=x+iy with 0<x<y, continue the proper-time contour to
s=1+exp(i*pi/4)t, t>=0. The contour identity follows first in the overlapping
upper-left z sector, where the original and deformed integrals converge,
and then by analytic continuation. Along this contour, Z=zs satisfies
|arg Z|<3*pi/4. The exact split

\[
f(-Z)=\frac{\sqrt\pi e^{Z/4}}{\sqrt Z}
-\frac2Z\int_0^\infty e^{-t}(1+4t/Z)^{-1/2}\,dt
\]

follows from the incomplete-gamma integral for the complementary error
function. Here |1+4t/Z|>=1/sqrt(2), and
|1+exp(i*pi/4)t|>=1+t/sqrt(2). One integration by parts on the exponential
piece therefore gives

\[
K_2(z)/h=L(z)+R(z),\qquad
L(z)=-\tfrac14-2\sqrt\pi e^{z/4}z^{-3/2},
\]
\[
|R(z)|\le
2\sqrt\pi e^{x/4}|z|^{-3/2}
\frac{14\sqrt2}{y-x}
+\frac{2^{7/4}}{6|z|}.
\]

For every integer n>=20, define Y_n=8*pi*n+7*pi. The fixed-point map

\[
T_n(z)=6\operatorname{Log}z-4\log(8\sqrt\pi)
+i(8\pi n+4\pi)
\]

maps the unit disk about
6*log(Y_n)-4*log(8*sqrt(pi))+i*Y_n strictly into itself: the displacement
of its center is below 0.601 and its Lipschitz bound is below 0.013.
The resulting unique leading zero z_n^0 of L has Im(z_n^0)>500 and
0<Re(z_n^0)<Im(z_n^0)/10. These inequalities follow also from the decreasing
ratio [6*log(Y)-4*log(8*sqrt(pi))]/Y for Y>=500.

Write y=Im(z_n^0), r=200/y, H(z)=z/4-(3/2)Log(z). On |z-z_n^0|=r,

\[
|\Delta H|\ge r\{1/4-3/[2(y-r)]\},\qquad
|\Delta H|\le r\{1/4+3/[2(y-r)]\}<0.102.
\]

Using |exp(w)-1|>=|w|-|w|^2 exp(|w|)/2 gives the uniform numerical bounds

\[
y|L(z)|\ge 11.6416075221918159768485916849645515195498894644014,
\]
\[
y|R(z)|\le 6.65731819305369134411218001530020631191797394701807.
\]

The bounds use their worst case at y=500 and r=2/5. L has one simple zero
inside each disk: its local H increment has no other zero, and its modulus
is below 0.102, excluding nonzero multiples of 2*pi*i. Rouche's theorem
therefore gives one zero of K_2 inside every disk. The disks are disjoint.
This proves an infinite physical-sheet sequence; it does not exclude other
zeros outside these disks.

The new high-index evaluations at n=100,200,400 lie within their stated
disks. Their Im(sqrt(z_n)) values are respectively
`35.3485452376065193008566261588702650702684890388423`,
`50.0405341794306305915964959951880455847207551578352`, and
`70.8183079327210575818038625609153349924742976395100`.

## Consequence for ordinary Bromwich inversion

For every fixed real spatial k, the roots of omega^2=k^2+z_n include an
upper-half-plane sequence with Im(omega) asymptotic to sqrt(4*pi*n).
Restoring units multiplies these frequencies by c*Lambda. The transfer
function 1/K_2(omega^2-k^2) thus has no analytic upper half-plane above a
finite horizontal line.

A causal Green function of finite exponential order would have a Laplace
transform analytic in such a half-plane. Consequently the ordinary
Bromwich/Laplace retarded inverse requested for this preparation does not
exist in that function/distribution class. Selecting a different space of
generalized functions or deleting/displacing poles would require additional
prescriptions; none has been supplied or implemented. Individual growing
residue terms and finite pole sums are not reported as the full retarded
Green function.

Evidence: `sharp_analytic.json`, `sharp_analytic_wolfram.json`, and
`sharp_retarded_obstruction.json` under
`research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/`. Their producing
scripts and pooled-guard receipts retain the raw expressions, roots, contour
integrals, residuals, and constants. The Wolfram finite-contour run emitted
zero kernel messages. The separate Wolfram bilayer verifier completed cleanly in
`r3_wolfram_sturm.json`, verifying the displayed uniform-bound constants
with **zero Wolfram kernel messages**.
