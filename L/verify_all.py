"""Replay the independent L suites on local working copies. No archival Python code is loaded."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import shutil
import subprocess
import sys
import time

root=Path(__file__).resolve().parent
build=root/'build'
dirs=['sk','pairs','phase','general','pairs-general','phase-general','weighted-witness']
def digest(path):return sha256(path.read_bytes()).hexdigest()

def run():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):raise RuntimeError('Enable assertions.')
    manifest=root/'SHA256SUMS'
    if manifest.is_file():
        entries=manifest.read_text().splitlines()
        for line in entries:
            check,name=line.split('  ',1)
            assert name and not Path(name).is_absolute() and '..' not in Path(name).parts
            assert digest(root/name)==check,name
    # The 474 raw and archival comparison inputs must match the frozen byte hashes.
    input_dir=root/'sk/inputs'
    selected=(input_dir/'SHA256SUMS').read_text().splitlines()
    assert len(selected)==474
    for row in selected:
        check,name=row.split('  ',1)
        assert digest(input_dir/name)==check,name
    build.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=build) as scratch:
        work=Path(scratch)
        for directory in dirs:
            shutil.copytree(root/directory,work/directory,ignore=shutil.ignore_patterns('__pycache__',
                'clang-cache','rectangles','kernel','endpoint','witness','scratch-scans'))
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',
                 CLANG_MODULE_CACHE_PATH=str(work/'compiler'),MPLCONFIGDIR=str(work/'matplotlib'))
        cmd={
            'endpoint':['replay_all.py'],
            'spherical':['certify.py'],
            'phase':['audit.py'],
            'regions':['run_rectangles.py','run_boundary.py','independent_jets.py'],
            'small-u':['obstruction.py','low_degree.py','maxima_degrees.py','maxima_point.py','high_maxima.py','bicert.py','finite_ranges.py','verify_cells.py','independent.py'],
            'small-u-second':['collar.py','odd_collar.py','obstruction.py','large_max.py'],
            'fixed-spectrum':['check_pi.py',['clang++','-std=c++20','-O3','-fno-fast-math','-ffp-contract=off','witness.cpp','-o','witness'],['./witness'],['./witness','--band'],'independent.py']
        }
        locations=dict(zip(cmd,dirs))
        # The first three dirs are sk, pairs, phase in the same order.
        def suite(name):
            here=work/locations[name]
            start=time.perf_counter()
            with (build/(name+'.log')).open('w') as out:
                for item in cmd[name]:
                    args=([sys.executable,'-B',item] if isinstance(item,str) else item)
                    print(' '.join(str(v) for v in args),file=out,flush=True)
                    subprocess.run(args,cwd=here,env=env,stdout=out,stderr=subprocess.STDOUT,check=True)
            if name=='regions':
                import csv
                def load(f):
                    with f.open() as h:return [[v for k,v in r.items() if k!='wall_seconds'] for r in csv.DictReader(h)]
                assert load(here/'certified-ranges.csv')==load(root/'general/certified-ranges.csv')
                assert load(here/'boundary-ranges.csv')==load(root/'general/boundary-ranges.csv')
            return name,round(time.perf_counter()-start,3)
        with ThreadPoolExecutor(max_workers=3) as pool:
            elapsed=dict(pool.map(suite,list(cmd)[:-1]))
        # The witness reads the same log table that the SK suite regenerates.
        key,seconds=suite('fixed-spectrum')
        elapsed[key]=seconds
        (build/'replay.json').write_text(json.dumps(elapsed,indent=2)+'\n')
        print('All seven independent suites passed; wall times in build/replay.json.')
if __name__=='__main__':run()
