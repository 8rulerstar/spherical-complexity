"""Re-evaluate the certificate and discriminating controls."""
from flint import arb as A
from shell_trial import compute, ROOT
import csv


def trial_before(e):
    with (ROOT.parents[1]/'margin/certified.csv').open() as f:
        return next(A(r['U_lo']) for r in csv.DictReader(f) if A(r['e']).overlaps(e))


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    for e,b,good,bad in [(A('.76'),5,A('.029883'),A('.02969')),
                           (A('.76317'),16,A('.006814'),A('.00630'))]:
        lo,hi=(p-b*e for p in compute(b))
        def upper_ok(t): return hi<t
        assert upper_ok(good)
        assert not upper_ok(bad) and lo>bad
        gain=trial_before(e)-hi
        assert gain>(A('.0055') if b==5 else A('.02462'))
        print('depth',e,'upper threshold PASS',good,'false threshold FAIL',bad,'trial lower',lo,'improvement at least',gain)
    for b in range(41):
        p=1/(1+(A('8.2')*b).exp())
        alpha=(p/(9600*(1+b)))**2
        assert 900*alpha<p/400 and 3*b*alpha.sqrt()<p/3200
    mod=(A('1.3')-A('.2')-A('2.01')**2/4)/4
    assert mod>A('.02') and mod<A('.023')
    print('moderate-field lower expression',mod,'shifted lower .023 FAIL')
