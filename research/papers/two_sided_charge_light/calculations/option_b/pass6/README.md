# Pass 6 author supplement

## Scope

Author-written post-baseline controls, awaiting final inspection. The frozen 172-file baseline and completed 116/40/27 symbolic layers are unchanged. Round 4's author-reported verdict concerns Pass 5, not these additions.

- optics/: twelve positive-energy pole-grading full-resolvent cases, with independent sparse midpoint comparisons at the finest ramp mesh.
- monopole/: three instrumented rest-offset protocols, the sampled optical gap, and a Fourier decomposition of the preserved closed-loop final velocity.
- analytics/: saved-result zero-width fits, high-precision calibration arithmetic, and 31 new paired SymPy/Wolfram identities. The first coordinate-domain assumption control is preserved separately.

All producers have explicit input/output arguments, refuse existing results, and ran through the included shared guard with zero swap and no deadlines. No completed earlier physics/CAS layer was replayed. The rest-offset reproductions are the new instrumented runs explicitly requested for Pass 6.

Ordinary standalone reproduction consumes these results and never launches these producers. All required portable numerical inputs are included. The closed-loop velocity exporter is archival: it needs the historical NPZ state; its exact velocity export and checksum are supplied so the Fourier diagnostic has a standalone input without that runtime state.

## Guarded commands for deliberate fresh calculations

Use fresh output and log paths, not the completed filenames. From the package root:

    python scripts/s11c_guarded_run.py --pool paper2-pass6 --memory-gib 8 --log-directory _scratch/s11c/new-pole -- python calculations/option_b/pass6/optics/pole_resolvent.py --input calculations/option_b/pass6/optics/pole_config.json --output _scratch/new-pole-results.json
    python scripts/s11c_guarded_run.py --pool paper2-pass6 --memory-gib 8 --log-directory _scratch/s11c/new-offset -- python calculations/option_b/pass6/monopole/rest_offset_divergence.py --input calculations/option_b/pass6/monopole/rest_offset_config.json --output _scratch/new-offset-results.json
    python scripts/s11c_guarded_run.py --pool paper2-pass6 --memory-gib 4 --log-directory _scratch/s11c/new-cas -- python calculations/option_b/pass6/analytics/run_verification.py --input calculations/option_b/pass6/analytics/verification_config.json --output _scratch/new-cas-results --log-dir _scratch/new-cas-logs

The CAS runner refuses a live Wolfram kernel and starts its two engines sequentially. A licensed kernel is only needed to perform new verification, not to build or validate the paper.
