"""One entry point for the non-Arb audit. Argument --export-reference times optional old geometry export."""
import argparse,json,os,subprocess,sys
from time import perf_counter
from pathlib import Path
from hashlib import sha256
from prepare import HERE

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export-reference',action='store_true',help='regenerate reference split symbols using the historical software evaluator')
    args=parser.parse_args()
    tasks=[]
    if args.export_reference:tasks.append(('old geometry export',['reference_geometry.py']))
    tasks.extend([('law calibration and hinges',['law.py']),('trial polynomial input',['kernel_inputs.py']),
                  ('compile quadrature',['clang++','-std=c++20','-O3','-ffp-contract=off','-fno-fast-math','kernel.cpp','-o','kernel']),
                  ('all tensor integrals',['all_integrals.py']),('separate full-domain tree',['run.py']),
                  ('all original leaves',['replay_reference.py'])])
    report={}
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',CLANG_MODULE_CACHE_PATH=str(HERE/'clang-cache'))
    start=perf_counter()
    for name,cmd in tasks:
        if cmd[0].endswith('.py'):cmd=[sys.executable,'-B',*cmd]
        t=perf_counter()
        res=subprocess.run(cmd,cwd=HERE,env=env,text=True,stdout=subprocess.PIPE,check=True)
        report[name]=perf_counter()-t
        print(name,f'{report[name]:.6f} sec',res.stdout.strip(),flush=True)
        if name=='all original leaves':(HERE/'reference-replay.txt').write_text(res.stdout)
        if name=='old geometry export':(HERE/'export-time.txt').write_text(f'{report[name]:.6f} seconds, historical evaluator + geometry recording (5 processes).\n')
    report['wall']=perf_counter()-start
    (HERE/'timings.json').write_text(json.dumps(report,indent=2)+'\n')
    print('reference geometry SHA256',sha256((HERE/'reference-tree.gz').read_bytes()).hexdigest())
if __name__=='__main__':main()
