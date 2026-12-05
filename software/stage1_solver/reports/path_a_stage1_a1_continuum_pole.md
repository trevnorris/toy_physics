# Stage A1: refined local continuum pole enclosure

Baseline: `73289231ef96283fe8917db301374f5c97aece05`, branch `ledger-v3-rebuild`. The global bilayer census remains outside the completed Stage A1 cap. This report assigns no clearance or gate verdict.

For **R3-smooth, ε = 0.1, Pop-S0, m = 0, ξ = 0, spin 0**, the full physical-sheet kernel has exactly one simple nonzero zero in the disk centered at

`z/κ² = 91.868446103486047170080625200691399154270405300562572344235766588463998570448943207 + i 10.98296045805735604592490861586570457553046179628415561700229958476257592905848342423`

with radius `0.7321973638704904030616605743910469717020307864189437078001533056508383952705655616156`. The center is an auxiliary comparison-function zero, not an exact location assigned to the physical continuum zero. Real coefficients supply the conjugate disk. At `k/κ = 0.01`, the positive-real-part frequency obeys

`0.52764 < Im[ω/(cκ)] < 0.61715`.

Positive imaginary frequency is enclosed at all six prescribed wave numbers. This pole contributes classical growth. It constrains this particular preparation as a persistent gravity sector; it does not derive Newtonian free fall or classify the other preparations.

The refinement uses 80 positive continuum eigenvalue intervals from **8192-cell** lower/upper step-potential comparison operators, the exact zero mode, and a bound on the complete infinite smooth KK tail. The saved 100-digit interval Sturm calculations have no node-count discrepancies. Exact-rational audits verify strictly signed transfer subtractions, cell phase below π, and explicit outward padding of serialized spectral/domain endpoints. No spectrum is replaced by a finite KK truncation.

The full `H = K/z` uncertainty bound is `0.02250710724962774834788302932806905110674374432981904028394527768895052729550597121716`. Interval images cover each certified circle, enclose its comparison winding as the unique integer 1, and establish the physical-versus-comparison Rouché inequality. The smallest certified circle gives the root disk above. A larger concentric circle, also with count 1, gives the tighter residue enclosure, with absolute Cauchy error bound `0.74295629763963994258871128013158502593569559105025269122694814653266915964647822653`. It remains too broad to establish a residue sign. The earlier 4096-cell certificate and report are preserved.

Independent Wolfram integration by parts and denominator-moment recurrence verify the comparison kernel and its derivative at three complex points; direct high-precision Feynman-parameter quadrature checks nine representative logarithmic moments. The run completed with **zero kernel messages**. The earlier independent SymPy/Wolfram window, derivative, endpoint and potential identities also have zero symbolic residuals. Independent contour-endpoint verification completed cleanly in `r3_local_contour_verify8192_eps0p1_s0_fr_n5.json` with **zero Wolfram kernel messages**; the global/adjacent-sheet census remains outside the completed cap.

Evidence: [refined contour and pole](/var/projects/toy_physics/research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_pole_refined8192_eps0p1_s0_fr_n5.json), [padded continuum spectral bounds](/var/projects/toy_physics/research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_interval_serialized8192_eps0p1.json), [exact input audit](/var/projects/toy_physics/research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_closed_input_audit8192_eps0p1.json), [independent Wolfram operands](/var/projects/toy_physics/research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_local_verify8192_eps0p1_s0_fr_n5.json), [original local certificate](/var/projects/toy_physics/research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_pole_contour_eps0p1_s0_fr_n5.json). Guard records and immutable input pins remain under `_scratch/s11c/path_a_stage1_a1_*` and `_scratch/path_a_stage1_a1/runs/`.
