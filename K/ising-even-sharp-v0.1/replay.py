"""Replay the fixed-split certificate, leaving the reference logs untouched."""
import argparse, hashlib, subprocess, sys
from pathlib import Path
if not __debug__: raise SystemExit("Enable assertions")
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--quick',action='store_true')
args=parser.parse_args()
for line in (root/'SHA256SUMS').read_text().splitlines():
    digest,name=line.split('  ',1)
    if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:
        raise SystemExit('Hash mismatch: '+name)
def run(script,*flags):
    print('Running',script,*flags,flush=True)
    subprocess.run([sys.executable,'-B',str(root/'check'/(script+'.py')),*flags],check=True)
for script in ('regression','audit','algebra','identity','floorz','ends49','endsexact','tail49','tailproof'):
    run(script)
if not args.quick:
    for script in ('wide','exactcert'):
        for mode in ('near','mid'):run(script,mode)
print('PASS: quick checks' if args.quick else 'PASS: full replay')
