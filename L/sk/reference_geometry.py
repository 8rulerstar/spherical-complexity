"""Optional exporter of old split decisions. This process is outside the independent verifier.

Only the original evaluator and its decimal inputs decide the reference tree.
The observer adds one streaming symbol at each pop. No original file is written.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from decimal import Decimal
import gzip,hashlib,sys
from prepare import HISTORICAL as SOURCE,HERE
EXPECTED='c53cb3a03ef1657d4838cad08744667453ae975cc68f8ec8ae62b56ee95ec7ca'

def generate(item):
    i,tile=item
    original=SOURCE/'translate_independent.py'
    content=original.read_text()
    assert hashlib.sha256(content.encode()).hexdigest()==EXPECTED
    def inject(old,new):
        nonlocal content
        assert content.count(old)==1
        content=content.replace(old,new)
    inject('leaf+=1;continue\n        cq', "tokens.append('e');leaf+=1;continue\n        cq")
    inject('if ok:leaf+=1;continue', "if ok:tokens.append('s');leaf+=1;continue")
    inject('        if axis==0:',"        tokens.append('qxy'[axis])\n        if axis==0:")
    tokens=[]
    scope={'__file__':str(original),'__name__':'reference_export','tokens':tokens}
    exec(compile(content,str(original),'exec'),scope)
    row=(SOURCE/tile).read_text().split()
    n=scope['certify'](Decimal(row[1]),Decimal(row[2]),scope['bank'](row[6:]))
    ref=(SOURCE/('translated-independent-'+tile)).read_text().split()
    assert n==int(ref[2])==len(tokens)
    return row[1]+' '+row[2]+' '+''.join(tokens)+'\n'
if __name__=='__main__':
    tiles=(SOURCE/'selected.txt').read_text().splitlines()
    with ProcessPoolExecutor(5) as pool, (HERE/'reference-tree.gz').open('wb') as raw:
        with gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0) as target:
            for line in pool.map(generate,enumerate(tiles)):
                target.write(line.encode('ascii'))
    print('Exported 109 reference trees, original counts verified.')
