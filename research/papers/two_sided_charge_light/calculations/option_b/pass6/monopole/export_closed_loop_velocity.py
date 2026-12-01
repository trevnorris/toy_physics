#!/usr/bin/env python3
"""Archival export from the documented Pass 4 state; not a physics replay."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
if a.output.exists():raise SystemExit('Existing export')
with np.load(a.input) as d:
 result=dict(side=32,time=float(d['t']),edge_and_corner_velocity=d['v'][:-2].tolist(),source_state_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),origin='Pass 4 B_closed_loop_final_state.npz; documented checksum in B_closed_loop_results.json; exact float64 velocity values, no state evolution')
a.output.write_text(json.dumps(result,separators=(',',':'))+'\n')
