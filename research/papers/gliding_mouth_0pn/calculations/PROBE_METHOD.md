# Post-baseline single-mouth protocol and coverage

This is the user-authorized Option B experiment, separate from all 105 files of evidence/ at a635c83c. Source and configurations are in single_mouth_probe.py. The original ten configurations were fixed before their launches; no analytic force or mass target enters evolution or a stopping condition. All times are substrate t. No production state or reserved-radius data is loaded.

For rho=cs=R=1, DeltaPhi=.02, zeta=.5, material mass is 7/9 times isolated 6*pi*DeltaPhi^2. No carrier mass is assigned. With C=<phi>-U X-DeltaPhi and force D*(g-U), twice differentiating the constraint gives

D*[<b,b>+(g-U)^2/Mbody] =
-<b,laplacian(phi)> - 2*v*<grad b,p> - <second_x b,phi>*v^2 + Udd*X + 2*Ud*v.

Position RATTLE solves C at the new time using old source and (g-U) directions. Its scalar Jacobian is <b_new,dt^2*b_old/2>+(g_new-U_new)*dt^2*(g_old-U_old)/(2*Mbody). Velocity RATTLE enforces <b,p>+(g-U)*v-Ud*X=0. Instantaneous acceleration is recomputed from the twice-differentiated constraint at each observation. Adding only a mechanical force would be a different model.

Energy is Tbody+Efield (constant rim/internal rest energy omitted). Its derivative is D*Ud*X, not Fext*v alone: the constraint changes reservoir work as the mouth moves. Work is trapezoid-integrated at every step. Error/transfer, drop and velocity residuals are reported separately.

Primary: L=128,N=255,dt=.1,t_end=100; C2 quintic turn-on over 0..20, amplitude 1e-6; frequencies 0 (plateau), .3,.5,.7,1. Controls: L=96,N=191 and L=128,N=191 for plateau and .7; dt=.05 on the primary grid at .3,.5,.7,1; the .3,.5,1 controls were added in the pre-deposit revision. Box control ends at 80, others at 100, before geometric image return. Periodic zero-mode preparation remains present throughout.

Storage compression is exact for axial motion. Modes with common kx and ky^2+kz^2 obey the same ODE and source history. Their multiplicities, doubled for kx>0 conjugate pairs, sum to N^3; square-root weights enter b,phi,p as in the frozen rFFT representation. This is neither continuum angular quadrature nor a radial grid. General transverse motion is outside this reduction.

Plateau uses 40<=t<=75. Frequency .7 uses integer periods ending at 75 and starting after 40, identical across controls. Other frequencies use complete periods ending at 100 and starting after 40. Complex amplitudes are least-squares cos/sin coefficients with constant and linear nuisance trend: signal extraction, not physics-parameter fitting. The e^(-i omega t) convention gives Z=gamma-i*omega*(Mbody+Re Mf). Analytic predictions use measured mean D^2 to normalize source strength; the PDE evolves without that response formula. All raw samples and reduction formulas are bundled.

This finite-box, finite-step, finite-amplitude test checks the stipulated external coupling and linear response. It leaves the microscopic probe law, physical replenishment, shape stability and relaxed-radius PDE open. It removes pair-force ambiguity in this preparation, without changing the two-body comparator's status. Formal independent review remains pending.


## Uniform-return background diagnostic (saved trajectories)

Near the initialized source origin, the isotropic periodic correction satisfies -laplacian(delta phi)=-q/L^3. Its regular quadratic term is q*(x^2+y^2+z^2)/(6*L^3), with axial gradient q*X/(3*L^3). The saved single-mouth preparations have rho=R=cs=1. To leading order in probe amplitude, use Fbg=D(t)^2*X/(3*L^3) and compute Mf_accounted=(Fext+Fbg)/a-Mbody at every saved sample in the unchanged 40<=t<=75 window. Raw mass ratios and residuals remain intact; the added summary rows retain Fbg, raw/accounted ratios and the predicted raw shift.

The source initially sits at X(0)=0. The initialized background coefficient uses D(0); replacing D(t)D(0) by D(t)^2 is a leading linear-response approximation. This local quadratic subtraction does not remove all periodic images, source-history changes, mesh or step errors and does not change any trajectory. No coefficient or time window is fitted to the desired mass.

The raw fractional mass shift is -4*pi*R*cs^2*X/(L^3*a). During the accelerated plateau X/a is positive, so the apparent mass is depressed. For a pure harmonic component, X/a=-1/omega^2 and the shift is positive, +4*pi*R*cs^2/(omega^2*L^3). It is a reactive effect, with the magnitude retained in every frequency result. Constant/linear motion from turn-on is distinct from this harmonic component; existing demodulation separates the response with nuisance trends.

## Complete two-level refinement

Only three additional half-step cases were run. The prior ten raw results remain unchanged. For each observable Y, e_h=Y_h/Y_analytic-1 uses the measured mean D^2 of that run. The summary reports e_0.1/e_0.05 and Richardson residual e_R=(4 e_0.05-e_0.1)/3. This extrapolates normalized response, not a force or fitted physical parameter. The same declared window, number of cycles, and nuisance basis are used at both steps. No transient removal or window adjustment was introduced after inspecting refinement.

The omega=.3 window contains only two full cycles. Its damping error barely changes under halving, so that residual cannot be assigned to leading dt^2 truncation. Its cause is not separately resolved by these controls; periodic background, finite window, startup and grid effects remain candidates. A third step size and/or a separate window/domain study would be future tests, outside this three-run revision. Higher-frequency near-four ratios support the expected Verlet order where other residuals are smaller.

## Saved-data intake slope and harmonic-accounted refinement

No new evolution is used. On each existing plateau's 40..75 window, form x=v^2/cs^2 and y=D(t)/D(0)-1-U(t)X(t)/DeltaPhi. Ordinary least squares fits y=b0+b2*x with a free intercept. The source weight is inferred as 2*b2. The scripts retain every (t,x,y), the intercept, fit RMS and a separate through-origin slope. The primary/box/grid free slopes are -0.3327468159697021, -0.33297414376341505 and -0.3327467480805794. Their intercepts are -2.4475023486491136e-08, -1.733036808563377e-08 and -2.4476193063621587e-08; through-origin slopes are -0.3404732310821606, -0.33838802549360136 and -0.34047314905803644. Thus the sub-0.2% agreement with -1/3 pertains specifically to the free-intercept slopes. Startup, acceleration and periodic effects have not been separated by an independent velocity scan.

The harmonic background shift previously reported relative to Mf(0) is multiplied by Mf(0)/Re Mf(omega) to match the reactive-error denominator. Subtract this specified positive term from the existing Richardson residual e_R; preserve e_0.1, e_0.05, their ratio and e_R. No additional coefficient is fitted, and damping remains unchanged. The D-squared normalization cancels from this added term. The result assumes the leading local quadratic background and harmonic acceleration a=-omega^2*X; it is a diagnostic of the existing periodic histories, not a modification of their forces or a new free-space evolution. The two-cycle low-frequency caveat and two-level extrapolation assumption still apply.
