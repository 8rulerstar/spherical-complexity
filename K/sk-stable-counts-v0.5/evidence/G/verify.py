"""Replay the certified values and compare independent boundary expansions."""
import csv
import sys
from pathlib import Path
from decimal import Decimal
from subprocess import run

G=Path(__file__).resolve().parent
def execute(folder, name, *args):
    out=run([sys.executable,'-B',name,*args],cwd=G/folder,check=True,capture_output=True,text=True)
    print(f'{folder}/{name}',*args,'passed',flush=True)
    return out.stdout

def read(path):
    with (G/path).open() as file:
        return list(csv.DictReader(file))

if __name__=='__main__':
    for folder,name in [('replica-action','constants.py'),('tail','check.py'),('tail','cube_trial.py'),
                        ('dcl','landau.py'),('bounds','independent.py')]:
        execute(folder,name)
    for mode in ('sub','super','rs','endpoint'):
        out=execute('bounds','saddle.py',mode)
        assert 'altered equation ratio' in out
    coefs={10:read('replica-action/direct-10.csv'),12:read('replica-action/direct-12.csv')}
    for hi in coefs[12]:
        lo=next(r for r in coefs[10] if r['exponent']==hi['exponent'])
        for field in ('annealed_defect_over_delta3','canonical_RS_1RSB_split_over_delta5'):
            assert abs(Decimal(hi[field])-Decimal(lo[field]))<Decimal('1e-18')
    near=read('dcl/precision-saddle.csv')[-1]
    assert abs(Decimal(near['gap_over_delta3'])-Decimal('14.40609703287439'))<Decimal('6e-8')
    assert abs(Decimal(near['cubic_remainder_over_delta4'])-Decimal('25.34496282288393'))<Decimal('0.000002')
    actual=read('comparison-points.csv')
    cases={Decimal(r['depth']):r for r in actual}
    assert actual[0]['RS_vs_bracket_numerical']==actual[0]['one_step_vs_bracket_numerical']=='same critical limit'
    ids=['.675','.68','.69','.70','.72','.74','.755','.7578']
    for e in ids:
        row=cases[Decimal(e)]
        assert row['RS_vs_bracket_numerical']==row['one_step_vs_bracket_numerical']=='inside'
    assert cases[Decimal('.763')]['one_step_vs_bracket_numerical']=='above'
    print('matched orders; critical and finite-depth controls passed')
