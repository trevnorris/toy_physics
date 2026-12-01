#!/usr/bin/env python3
"""Run the unchanged modal diagnostics with the explicitly binary guide class.

The dependency injection changes only the phase-assignment/eigenproblem class.
The existing five-width diagnostic source and results are preserved unchanged.
"""
import argparse
import json
from pathlib import Path
import modal_uniform
from binary_diagnostics import BinaryGuide
from optics_diagnostics import sha


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args()
    if a.output.exists():raise SystemExit('Refusing to replay/overwrite binary modal output')
    provenance={'status':'author-written post-baseline supplement; not independently reviewed',
                'source_sha256':sha(__file__),'input_sha256':sha(a.input),
                'dependencies':{name:sha(Path(__file__).with_name(name)) for name in ['binary_diagnostics.py','optics_diagnostics.py','modal_uniform.py']},
                'phase_assignment':'Binary directional midpoint; equality at the faces belongs to the brane',
                'scope':'New binary preparation only; no repeat of the five completed interval-average preparations'}
    print(json.dumps({'test':'binary_modal_provenance',**provenance}),flush=True)
    modal_uniform.CartesianGuide=BinaryGuide
    try:
        modal_uniform.main()
    finally:
        if a.output.exists():
            obj=json.loads(a.output.read_text());obj['binary_provenance']=provenance
            a.output.write_text(json.dumps(obj,indent=2,allow_nan=True)+'\n')


if __name__=='__main__':main()
