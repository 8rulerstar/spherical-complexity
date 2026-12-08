"""Signed annular overlaps at fixed total overlap, by exact ordered tensor sums."""
from fractions import Fraction as F
from itertools import product

def entries(gram,removed):
    vals={k:F(0) for k in ('unconditional','nested','annular')}
    for word in product(range(len(gram)),repeat=6):
        x=F(1)
        for j in word: x*=gram[j]
        vals['unconditional']+=x
        if max(word)>=removed: vals['nested']+=x
        if max(word)>=removed or len(set(word))>1: vals['annular']+=x
    return vals

def block_cosines_to_gram(cs):
    u=(F(1,2),F(0)); out=[]
    for c,s in cs:
        assert c*c+s*s==1
        v=(c/2,s/2)
        assert sum(x*x for x in v)==F(1,4)
        out.append(sum(x*y for x,y in zip(u,v)))
    return out

def main():
    a=(F(3,5),F(4,5)); b=(-a[0],a[1]); o=(F(0),F(1))
    for cs,flag in [([a,b,o,o],'annular'),([a,o,o,b],'nested')]:
        gram=block_cosines_to_gram(cs)
        res=entries(gram,3); base=entries(block_cosines_to_gram([o]*4),3)
        assert sum(gram)==0 and res['unconditional']==base['unconditional']==0
        assert res['nested']==sum(gram)**6-sum(gram[:3])**6
        assert res['annular']==sum(gram)**6-sum(x**6 for x in gram[:3])
        assert res[flag]<base[flag]==0
        print(flag, 'same total q=0 and same single-point masses; exact counterexample',res[flag])
if __name__=='__main__': main()
