#!/usr/bin/env python3
"""Run a new thickening mesh with the unchanged archived fitted-sharp source."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    a = ap.parse_args()
    if a.output.exists():
        raise SystemExit('Refusing to overwrite/replay an existing control output')
    cfg = json.loads(a.input.read_text())
    source = (a.input.parent / cfg['archived_source']).resolve()
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    provenance = {
        'status': 'author-written post-baseline supplement; not independently reviewed',
        'source': cfg['archived_source'], 'source_sha256': digest,
        'wrapper_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'config_sha256': hashlib.sha256(a.input.read_bytes()).hexdigest(),
        'scope': 'New thickening mesh; archived fitted-sharp equations and implementation unchanged',
    }
    print(json.dumps({'test': 'provenance', **provenance}), flush=True)
    if digest != cfg['archived_source_sha256']:
        raise SystemExit('Archived source hash changed')
    a.output.parent.mkdir(parents=True, exist_ok=True)
    result = subprocess.run([sys.executable, str(source), '--input', str(a.input),
                             '--output', str(a.output)], check=False)
    if a.output.exists():
        obj = json.loads(a.output.read_text())
        obj['pass4_provenance'] = provenance
        a.output.write_text(json.dumps(obj, indent=2) + '\n')
    raise SystemExit(result.returncode)


if __name__ == '__main__':
    main()
