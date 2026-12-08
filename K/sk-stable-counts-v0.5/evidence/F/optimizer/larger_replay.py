"""Independent physical-coordinate quadrature of four positive finite trials."""
import mpmath as mp
from replay import saddle,signed_trial

rows=(
    ('.675','.01','3.2361823559e-10','3.2361823561e-10'),
    ('.72','.025','3.30071527e-8','3.30071534e-8'),
    ('.72','.05','5.15286e-7','5.15593e-7'),
    ('.72','.075','1.21941e-6','2.92451e-6'),
)
if __name__=='__main__':
    assert __debug__ and len(rows)==4
    last=None
    for e,q,low,high in rows:
        m=2*mp.mpf(e)
        if e!=last:
            lam,prec,v=saddle(m)
            last=e
        x=signed_trial(m,lam,prec,v,mp.mpf(q),mp.mpf(5))
        assert mp.mpf(low)<x<mp.mpf(high)
        if e=='.72' and q=='.075':
            assert x<mp.mpf('3e-6')
        print('depth',e,'q',q,'direct pair excess',mp.nstr(x,35),flush=True)
