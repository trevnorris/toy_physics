# Rest-offset and branch diagnostics

The instrumented direct-coordinate evolution preserves the frozen Stage 2 operation order and configuration. It adds the exact diagnostic projector from the Pass 4 instrumented attachment source after the baseline sample has been formed; the projected velocity never enters the force update. All 295 baseline rows are compared field by field, including numerical values and nonnumeric metadata; agreement is reported descriptively and is not a target assertion.

The normalized divergence is a_lat times the trapezoidal post-drive mean L2 norm divided by v_ET=sqrt(2 mean(E_transverse)/I_edge), with a_lat=1 and I_edge=2. Rest-offset means use 48 samples over [23.039020411415656,45.43806803362532]. This energy-derived velocity scale is not the edge-only norm.

The optical gap and acoustic maximum are extrema over all 32^3 Fourier wavevectors using the frozen fifteen-coordinate spring matrix. They do not prove a global continuum-Brillouin-zone bound. The two lowest positive branches at nonzero k are the acoustic subspace used by the baseline diagnostics.

A separate final-state projection checks the proposed assignment of closed-loop raw divergence entirely to optical branches. The exact velocity export is supplied as JSON, with its original NPZ checksum tied to the Pass 4 result. The diagnostic has no time evolution and needs only the portable JSON. Norms of different branch divergences do not add: the divergence map does not preserve mass-weighted modal orthogonality. A final sample is not a post-drive time-mean decomposition.
