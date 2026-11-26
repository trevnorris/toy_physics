# Radius 4 · accepted steps 5–10

One quantum, primary gauge $10^{-8}$, fixed distant phase difference 0.4510084282857874. Each accepted row uses matched internal fields. Step 5 is the endpoint of the earlier pilot. Steps 6–10 use the transported-Hessian driver. The final accepted geometry is step 10. [Readout and interpretation](mouth_r4_pause10.md) · [Full-precision data and state digests](../../../research/pde_ledger_v3/_measurements/mouth_r4_pause10.json)

## Geometry and drainage

| Step | Depth $L$ | Exit $R_e$ | Min $R$ | Min at $t$ | Max $R$ | Feed $Q$ | Dense/subsonic % | Feed–bulk absolute error | Melt depth | Melt depth / $L$ | Free $χ=0$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 0.81804544 | 3.16484193 | 3.16484193 | 1.00 | 4.00000000 | 10.04306786 | 61.96827 | 2.1139e-13 | 0.36222382 | 0.44279181 | 48974 |
| 6 | 0.81639656 | 3.08670170 | 3.08670170 | 1.00 | 4.00000000 | 9.64210662 | 58.28609 | 3.1264e-13 | 0.36222382 | 0.44368612 | 54087 |
| 7 | 0.81474320 | 3.01049076 | 3.01049076 | 1.00 | 4.00000000 | 9.24176115 | 54.83160 | 9.2371e-14 | 0.36222382 | 0.44458649 | 61177 |
| 8 | 0.81266199 | 2.91786770 | 2.91786770 | 1.00 | 4.00000000 | 8.74508595 | 50.67862 | 2.6468e-13 | 0.36222382 | 0.44572507 | 59909 |
| 9 | 0.81127265 | 2.82809435 | 2.82809435 | 1.00 | 4.00000000 | 8.25312240 | 46.02463 | 1.5987e-14 | 0.36222382 | 0.44648840 | 61972 |
| 10 | 0.80961742 | 2.72400469 | 2.72400469 | 1.00 | 4.00000000 | 7.67593208 | 39.60298 | 9.7700e-14 | 0.36222382 | 0.44740122 | 50283 |

The dense/subsonic fraction weights the **positive incident disk current** on samples with $n>0.5$ and total Mach number below one, including swirl. The melt depth is the first sampled fully melted cross-section.

## Accepted coordinates and their signed generalized forces

| Step | Log depth $q_0$ | Scaled log exit $q_1$ | Mean width $q_2$ | Depth asymmetry $q_3$ | Waist profile $q_4$ | Polar distortion $q_5$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | +0.030695922 | -0.396607653 | +0.012735811 | -0.082487842 | +0.116773493 | +0.024287319 |
| 6 | +0.028678253 | -0.496607653 | +0.014379300 | -0.099894386 | +0.137060206 | +0.023777827 |
| 7 | +0.026651013 | -0.596607653 | +0.016376888 | -0.116911182 | +0.157135001 | +0.023277022 |
| 8 | +0.024093302 | -0.721607653 | +0.019259729 | -0.137716463 | +0.181971694 | +0.022657761 |
| 9 | +0.022382220 | -0.846607653 | +0.021191025 | -0.157513516 | +0.205129817 | +0.022498646 |
| 10 | +0.020339852 | -0.996607653 | +0.023880546 | -0.180849522 | +0.232699786 | +0.022299228 |

| Step | $F_0$ | $F_1$ | $F_2$ | $F_3$ | $F_4$ | $F_5$ | Peak absolute force |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | -0.074807761 | -0.655038473 | +0.805255033 | -0.633316094 | +0.588413974 | -0.001348237 | 0.805255033 |
| 6 | -0.078405976 | -0.667982957 | +0.783220865 | -0.601437442 | +0.587405171 | -0.000919259 | 0.783220865 |
| 7 | -0.089176910 | -0.684252530 | +0.721806815 | -0.539861227 | +0.569795779 | -0.000701146 | 0.721806815 |
| 8 | -0.094925186 | -0.707880104 | +0.597859151 | -0.427554814 | +0.527951775 | -0.000310803 | 0.707880104 |
| 9 | -0.085354755 | -0.705845708 | +0.567948966 | -0.392888592 | +0.517881302 | -0.000656458 | 0.705845708 |
| 10 | -0.090566731 | -0.711191040 | +0.462416700 | -0.298328235 | +0.477870459 | -0.001457787 | 0.711191040 |

## Acceptance, relaxation and orientation

| Step | Trust cap | Max abs Δq | α | Backtracks | ΔE transported | ΔE matched | Matched / transported | Matched cycles | Peak internal residual | Certified min $J_{inv}$ | Wall time (min) | Relaxed $s^T y$ | Hessian base / refresh |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 0.035 | 0.035 | 1.0 | 0 | -0.0308856890 | -0.0319402195 | 1.034143 | 6 | 1.733617e-05 | 1.2839415e-05 | 33.2355 | -0.000134197189 | pilot diagonal |
| 6 | 0.100 | 0.100 | 1.0 | 0 | -0.0832794644 | -0.0903366075 | 1.084740 | 2 | 8.7522065e-05 | 1.3331825e-06 | 14.8785 | -0.000689914561 | 5 / no |
| 7 | 0.100 | 0.100 | 1.0 | 0 | -0.0837027080 | -0.0906589513 | 1.083107 | 3 | 4.139883e-05 | 5.9396151e-06 | 26.9356 | -0.000124668406 | 5 / no |
| 8 | 0.125 | 0.125 | 1.0 | 0 | -0.1022945299 | -0.1129380791 | 1.104048 | 3 | 4.2382793e-05 | 1.3589171e-06 | 27.4134 | +0.000765246943 | 5 / no |
| 9 | 0.125 | 0.125 | 1.0 | 0 | -0.1001125072 | -0.1099320675 | 1.098085 | 4 | 8.8613663e-05 | 6.3209791e-06 | 70.5398 | +0.001247887962 | 8 / yes |
| 10 | 0.150 | 0.150 | 1.0 | 0 | -0.1161012345 | -0.1297339888 | 1.117421 | 13 | 9.473507e-05 | 1.5218677e-05 | 81.2467 | +0.002780985665 | 8 / no |

Each work and secant entry refers to the move **ending** at the indicated step. Step 5 includes its earlier final polish. All six geometry certificates cover 28,080 cells. During the interrupted step-11 trial, the transported energy change was −0.11308166940580122 and the two matched internal residuals were 0.017062122335227983 and 0.00017075435160816127. The latter exceeds the intermediate acceptance limit of 0.0001. All step-11 states remain archived as trial data.

## Curvature used to propose step 9

The twelve force probes are centered on **accepted step 8**, with $h=10^{-4}$. The energy Hessian is $-\partial F_i/\partial q_j$. Modes use the symmetric part, with their largest-magnitude component chosen positive. Both force projections are given so the proposal and the subsequently accepted state can be read separately. The induced infinity norm of the antisymmetric difference is 0.026263549875 against 414.441614350694 for the raw matrix. The maximum entrywise eigenpair residual is 8.527e-14.

| Mode | Eigenvalue | $v_0$ | $v_1$ | $v_2$ | $v_3$ | $v_4$ | $v_5$ | $v^T F_8$ | $v^T F_9$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1.2950132146 | +0.01055915 | +0.96507289 | +0.01774119 | +0.18522258 | -0.18412045 | +0.00058104 | -0.849951194 | -0.840142494 |
| 2 | 1.9914672220 | -0.00614633 | -0.20770879 | +0.65350610 | +0.56968843 | -0.45298950 | +0.00216003 | +0.055590650 | +0.059872794 |
| 3 | 8.9422881556 | +0.00608712 | -0.00147763 | -0.00507419 | -0.01101530 | -0.01581107 | +0.99978182 | -0.006514060 | -0.006875254 |
| 4 | 22.5668336773 | -0.07527674 | +0.05489149 | +0.12893974 | +0.53221341 | +0.83128549 | +0.02020401 | +0.256698827 | +0.262304862 |
| 5 | 131.3790018899 | +0.99339806 | -0.02015834 | -0.05035938 | +0.09280077 | +0.03979907 | -0.00468178 | -0.128800598 | -0.115010227 |
| 6 | 308.1645557845 | +0.08548321 | +0.14855897 | +0.74392725 | -0.59090038 | +0.26082687 | +0.00108924 | +0.721833237 | +0.677591265 |

## Sector energy and signed changes

The entries use the solver’s vortex/reference subtractions. Interior crystal includes the core and collar. Exterior crystal is the elastic work coupled to exterior order. The gauge enters total energy once. The maximum discrepancy between the sum of sectors and the native total is $1.46\times10^{-11}$.

| Energy sector | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Total | 92185.2251361276 | 92185.13479952012 | 92185.04414056879 | 92184.9312024897 | 92184.82127042217 | 92184.69153643338 |
| Meridional phase | 2.264754125858219 | 2.174335676262013 | 2.084056085332234 | 1.9720537354609626 | 1.8611138807450465 | 1.7309550315240352 |
| Carrier amplitude gradient | 0.17124458884676705 | 0.16849132798840208 | 0.1658734528461244 | 0.1628213836217452 | 0.1603762066605093 | 0.15778925063030644 |
| Vortex potential | 0.0420715521698742 | 0.042914283492989494 | 0.04364620951582645 | 0.044409565129689854 | 0.04509703085716832 | 0.04574516501894736 |
| Vortex side-wall | -0.4074229136330655 | -0.4036476858081565 | -0.3998960796547123 | -0.3953142319904937 | -0.39172261332257685 | -0.38773772336433737 |
| Order gradient | 45835.47813488942 | 45835.47771487628 | 45835.47652388144 | 45835.47407354959 | 45835.47488012689 | 45835.47446627642 |
| Order double well | 46346.93531623331 | 46346.93577033847 | 46346.93690914787 | 46346.93927766669 | 46346.93940715098 | 46346.94092791369 |
| Interior crystal | 0.3078920466175482 | 0.3078175162759619 | 0.3076795510348068 | 0.3074176053118585 | 0.3071199722849541 | 0.3065886327948266 |
| Exterior crystal | 0.43314550371580535 | 0.43140307997257465 | 0.42934820708705507 | 0.42646309489748996 | 0.42499853811988964 | 0.4228017455786005 |
| Gauge | 1.0129227499872673e-07 | 1.0716931557071088e-07 | 1.133269934925137e-07 | 1.2098268415273088e-07 | 1.2894728998701365e-07 | 1.410779200975694e-07 |

| Δ sector | 4 → 5 | 5 → 6 | 6 → 7 | 7 → 8 | 8 → 9 | 9 → 10 | 5 → 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Total | -0.031940219546 | -0.090336607478 | -0.090658951332 | -0.1129380791 | -0.10993206753 | -0.12973398878 | -0.53359969422 |
| Meridional phase | -0.030394168392 | -0.090418449596 | -0.09027959093 | -0.11200234987 | -0.11093985472 | -0.13015884922 | -0.53379909433 |
| Carrier amplitude gradient | -0.00078633694639 | -0.0027532608584 | -0.0026178751423 | -0.0030520692244 | -0.0024451769612 | -0.0025869560302 | -0.013455338216 |
| Vortex potential | +0.00041078242816 | +0.00084273132312 | +0.00073192602284 | +0.00076335561386 | +0.00068746572748 | +0.00064813416178 | +0.0036736128491 |
| Vortex side-wall | +0.00067690526125 | +0.0037752278249 | +0.0037516061534 | +0.0045818476642 | +0.0035916186679 | +0.0039848899582 | +0.019685190269 |
| Order gradient | -0.0030588658628 | -0.00042001313705 | -0.0011909948371 | -0.0024503318564 | +0.00080657729995 | -0.00041385046643 | -0.003668612997 |
| Order double well | +0.001796395125 | +0.00045410516032 | +0.0011388094063 | +0.0023685188135 | +0.00012948429503 | +0.0015207627075 | +0.0056116803826 |
| Interior crystal | +0.00013115157982 | -7.4530341586e-05 | -0.00013796524116 | -0.00026194572295 | -0.0002976330269 | -0.00053133949013 | -0.0013034138227 |
| Exterior crystal | -0.00071608320949 | -0.0017424237432 | -0.0020548728855 | -0.0028851121896 | -0.0014645567776 | -0.0021967925413 | -0.010343758137 |
| Gauge | +4.6613402513e-10 | +5.877040572e-09 | +6.1576779218e-09 | +7.6556906602e-09 | +7.9646058343e-09 | +1.2130630111e-08 | +3.9785645099e-08 |

The vortex potential and side-wall together rose on each move, by +0.00428 to +0.00535 on steps 6–10. Their opposition shows no monotonic acceleration. The combined order cost rose most on steps 9 and 10. The combined interior and exterior crystal energy fell on every move from 5 to 10.

## Wall at matched steps 5 and 10

| Normalized depth $t$ | $b_5$ | $b_{10}$ | Δ$b$ | Pole 5 | Pole 10 | Δ pole | Equator 5 | Equator 10 | Δ equator |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.00 | 4.00000000 | 4.00000000 | +0.00000000 | 4.00000000 | 4.00000000 | +0.00000000 | 4.00000000 | 4.00000000 | +0.00000000 |
| 0.15 | 3.93965132 | 3.94447710 | +0.00482578 | 3.94672146 | 3.95096850 | +0.00424704 | 3.93611625 | 3.94123140 | +0.00511515 |
| 0.34 | 3.85365728 | 3.83542892 | -0.01822836 | 3.87794460 | 3.85772815 | -0.02021645 | 3.84151362 | 3.82427931 | -0.01723432 |
| 0.50 | 3.73213089 | 3.63878330 | -0.09334759 | 3.74314667 | 3.64889736 | -0.09424931 | 3.72662300 | 3.63372627 | -0.09289673 |
| 0.70 | 3.48851705 | 3.23804063 | -0.25047642 | 3.48851705 | 3.23804063 | -0.25047642 | 3.48851705 | 3.23804063 | -0.25047642 |
| 0.85 | 3.29036702 | 2.91637649 | -0.37399053 | 3.29036702 | 2.91637649 | -0.37399053 | 3.29036702 | 2.91637649 | -0.37399053 |
| 1.00 | 3.16484193 | 2.72400469 | -0.44083724 | 3.16484193 | 2.72400469 | -0.44083724 | 3.16484193 | 2.72400469 | -0.44083724 |


## Isolated exit-radius probes on the step-10 fields

Each offset uses $R_e(δ)=R_{e,10}\exp(δ/4)$ from the same accepted step-10 data. Every other shape coordinate and all stored field/label coefficients remain fixed. $F_1$ and $F_2$ are minus the transported-energy derivatives with respect to the scaled log exit and mean width. The zero-offset row is the accepted checkpoint.

**Drainage and forces.** The feed readout is the requested $Q_{\rm in}$. The incident weak disk and bulk port are shown independently because the transported phase has a nonzero interior residual. The dense/subsonic share is a fraction of positive incident disk current.

| Δ$q_1$ | Exit $R_e$ | Certified min $J_{inv}$ | Feed $Q_{in}$ | Weak disk $Q$ | Bulk $Q$ | Dense/subsonic % | $F_1$ | $F_2$ | Peak internal residual |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.00 | 2.72400469 | 1.521867675e-05 | 7.67593208 | 7.67593208 | 7.67593208 | 39.60298 | -0.71119104 | 0.46241670 | 9.473507e-05 |
| -0.25 | 2.55896559 | 1.521867584e-05 | 7.67593208 | 6.16461920 | 7.61733362 | 27.71736 | 0.94345665 | 8.21980860 | 0.43162982 |
| -0.50 | 2.40392570 | 1.521867498e-05 | 7.67593208 | 4.93221746 | 7.56315948 | 15.44770 | 2.28678400 | 15.52238481 | 0.83701224 |
| -0.75 | 2.25827921 | 1.521867418e-05 | 7.67593208 | 3.93155937 | 7.51302721 | 0.00000 | 3.36668355 | 22.39508782 | 1.2177488 |
| -1.00 | 2.12145699 | 1.521867342e-05 | 7.67593208 | 3.12271132 | 7.46659311 | 0.00000 | 4.22379114 | 28.86078901 | 1.5753428 |
| -1.50 | 1.87217922 | 1.521867205e-05 | 7.67593208 | 1.95057362 | 7.38361155 | 0.00000 | 5.40366939 | 40.66024833 | 2.2266603 |
| -2.00 | 1.65219236 | 1.521867083e-05 | 7.67593208 | 1.20458031 | 7.31208104 | 0.00000 | 6.04787939 | 51.08942727 | 2.801246 |
| -3.00 | 1.28672871 | 1.521866882e-05 | 7.67593208 | 0.44813876 | 7.19667694 | 0.00000 | 6.32918478 | 68.43623361 | 3.7553893 |

**Probe energies.** Order combines its gradient and double-well terms. The amplitude-gradient and gauge components also enter the native total; their full-precision values are in the machine-readable record.

| Δ$q_1$ | Total | Δ total from step 10 | Phase | Vortex pot. + side | Crystal interior | Crystal exterior | Order |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.00 | 92184.6915364334 | +0.000000000 | 1.7309550315 | -0.3419925583 | 0.3065886328 | 0.4228017456 | 92182.4153941901 |
| -0.25 | 92184.7276058846 | +0.036069451 | 1.5468854205 | -0.3414721863 | 0.4428860148 | 0.5287341000 | 92182.3938029104 |
| -0.50 | 92185.1373432598 | +0.445806826 | 1.4137022117 | -0.3397750277 | 0.7852446993 | 0.7430519704 | 92182.3767046586 |
| -0.75 | 92185.8490644262 | +1.157527993 | 1.3192986217 | -0.3370866737 | 1.2959894661 | 1.0456103668 | 92182.3634267980 |
| -1.00 | 92186.8021319132 | +2.110595480 | 1.2541837887 | -0.3335841262 | 1.9426892280 | 1.4191025455 | 92182.3533891135 |
| -1.50 | 92189.2353943568 | +4.543857923 | 1.1839269479 | -0.3247987259 | 3.5365351982 | 2.3216061916 | 92182.3411022813 |
| -2.00 | 92192.1168486012 | +7.425312168 | 1.1619135824 | -0.3146217690 | 5.3888640815 | 3.3559171260 | 92182.3366171209 |
| -3.00 | 92198.3915437508 | +13.700007317 | 1.1781072013 | -0.2936441734 | 9.3899836216 | 5.5666077605 | 92182.3421216208 |

All seven probes passed the geometry and orientation guards. A zero dense/subsonic share is recorded wherever the incident-disk samples no longer meet both criteria.

The first probe changes the feed–disk difference from -9.77e-15 to -1.511312881 (disk minus feed). The full free-node phase-work identity closes within 5.65e-14 across the ladder. This accounts for the different phase energies at unchanged feed flux. The sector sums reproduce every native probe total within 1.46e-11.

## Phase energy, conjugate current and reservoir work

Let \(\phi\) be the meridional phase after extracting the straight vortex, \(c=\nabla\chi\), \(p=\nabla\phi\) and \(I\) the existing order inertia. In the active assembly the current is \(j=Kp\), with \(K=n[\mathbf 1-Icc^\top/(n+I|c|^2)]\). The phase sector is quadratic at fixed density, order and shape. In the discretization this gives

\[
 E_\phi=\tfrac12\int p\cdot j\,dV=\tfrac12\phi^\top A\phi,\qquad
 g_\phi=A\phi,\qquad 2E_\phi=\phi^\top g_\phi .
\]

The native force assembly includes the same energy on the incident and receiving sides. The separate vortex potential and side-wall sectors enter the reported total once each. [Phase integrand and current](../tools/mouth_supercore_joined_front.py#L181) · [Independent sector evaluation](../tools/mouth_cp10_field_shape.py#L163)

The feed phase is zero and the bulk phase is \(\Delta\Phi=0.4510084282857874\). The code defines \(Q_{\rm in}=-\sum_{\rm feed} g_\phi\) and \(Q_{\rm bulk}=+\sum_{\rm bulk}g_\phi\). Hence on **any** transported state
\[
 2E_\phi=\Delta\Phi\,Q_{\rm bulk}+\sum_{a\ \mathrm{free}}\phi_a\,g_{\phi,a}.
\]
At a stationary phase the last term vanishes. Invariance under a constant phase shift then gives \(Q_{\rm bulk}=Q_{\rm in}\). This proves the positive half-factor with the solver’s signs. The accepted step-10 phase energy is 1.7309550315240352 and the half-drop times intake is 1.7309550315240345. The maximum discrepancy across steps 5–10 is \(2.10\times10^{-10}\) at step 5. [Boundary conditions on moved geometry](../tools/mouth_r4_release_pilot.py#L116) · [Native port and disk fluxes](../tools/mouth_supercore_joined_front.py#L218)

**The active R4 calculation intentionally fixes the spatial phase difference and lets the intake respond.** Its energy is the reported physical energy plus the numerical gauge. On a stationary branch the differential is \(dE_*=-\mathbf F_D\cdot d\mathbf q+Q\,d\Delta\Phi\). A prescribed intake \(Q_0\) instead selects the boundary potential \(E_*-Q_0\Delta\Phi\) with the phase difference varied to enforce \(Q=Q_0\). Its force agrees at a matched physical state. Adding \(-\Delta\Phi\,Q(\mathbf q,\Delta\Phi)\) while retaining the existing fixed-drop path would introduce an additional force \(+\Delta\Phi(\partial_{\mathbf q}Q)_{\Delta\Phi}\). Such work requires a separately specified reservoir model. [Active energy](../tools/mouth_r4_release_pilot.py#L146) · [Signed force bank](../tools/mouth_r4_release_outer.py#L35) · [Fixed-phase preparation](mouth_exchange_carrier.md#L17) · [Winding and the meridional phase](mouth_wound_carrier.md#L12)

The fixed-intake alternative is documented and implemented. The earlier unwound radius-one bend retuned the bulk phase to hold \(Q_0=0.25\). Its near-bend stored-energy curvature was +0.02085, and the transformed mechanical potential gave −0.02018, agreeing with the holding-force test. A separate fixed-phase shape comparator checked the energy slope against integrated two-sided wall stress. These tests establish the ensemble convention used here. [Retuned fixed-current potential](../tools/mouth_empty_bend_offsets.py#L99) · [Measured bend curvatures](mouth_empty_bend_stiffness.md#L12) · [Fixed-intake ledger record](../../../research/pde_ledger_v3/_measurements/mouth_empty_bend_stiffness.json#L3) · [Fixed-phase wall-stress comparator](mouth_sealed_side_comparison.md#L13)

The project explicitly adopted reversible conversion for this branch. Its pressure-loaded alternative uses a specified \(-pV\) term, and a driven annulus separately accounts for reservoir power and conversion loss. A chemical-potential subtraction acts on particle number, with its corresponding contribution to the energy current. The spatial phase difference is conjugate to particle current in this stationary boundary problem. The ledger leaves the physical energy supplier and live boundary work for a freely sustained mouth open. [Route choice](mouth_exchange_balance.md#L5) · [Pressure–volume work](mouth_conversion_routes.md#L16) · [Powered flux test](mouth_coupled_conversion.md#L13) · [Common chemical reference](mouth_push_mean_throughput.md#L23) · [Open boundary-work and supply ledger](../../../research/pde_ledger_v3/directives/O2_SHARED_PHYSICS.md#L272)
