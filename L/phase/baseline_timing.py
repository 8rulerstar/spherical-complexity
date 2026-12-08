"""Optional benchmark of the archived Arb checker in a separate process, using temporary copies."""
import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
from shutil import copyfile
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

HERE=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('interpreter',help='Python interpreter with python-flint installed.')
    parser.add_argument('package',type=Path,help='Path to the K spherical-complexity-v2 package.')
    args=parser.parse_args()
    results={}
    for key,source in [('ground','checks/K/ground_variation.py'),('phase','checks/I/phase/certify.py')]:
        original=(args.package/source).resolve()
        with TemporaryDirectory(dir=HERE) as temp:
            script=Path(temp)/original.name
            copyfile(original,script)
            begin=perf_counter()
            result=run([args.interpreter,'-B',script.name],capture_output=True,text=True,cwd=temp,
                       env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'),check=True)
            elapsed=perf_counter()-begin
            assert len(result.stdout)>100
            if key=='phase':
                table=Path(temp)/'boundaries.tsv'
                ref=(args.package/'certificates'/'boundaries.tsv').read_bytes()
                assert table.read_bytes()==ref
                with table.open() as f, (HERE/'prior-phase.csv').open('w',newline='') as out:
                    writer=csv.writer(out)
                    writer.writerow(['p','archived_ball'])
                    for row in csv.DictReader(f,delimiter='\t'):
                        writer.writerow([row['p'],row['critical_c_arb']])
            (HERE/('prior-'+key+'.txt')).write_text(result.stdout)
            results[key]={'seconds_including_startup':elapsed,'program':source,
                          'program_sha256':sha256(original.read_bytes()).hexdigest()}
    (HERE/'prior-timing.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))


if __name__=='__main__':
    main()
