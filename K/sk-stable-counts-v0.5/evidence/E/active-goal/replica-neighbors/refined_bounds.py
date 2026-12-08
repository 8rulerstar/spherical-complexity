"""Directed scalar pressures on truncated, modified twenty-two-level paths."""
from certify import *
for e in ('.760','.762','.763'):
    B,qs,cs=path(e,'refined');result=rec(e,'refined',740,A(0),B/2)
    print(e,'levels',len(cs),'p(beta)-beta e in',result.lower(),result.upper(),flush=True)
    target,wrong={'.760':('.0252785','.0252778'),'.762':('.0130100','.0130090'),'.763':('.0035617','.0035600')}[e]
    assert result <A(target) and result>A(wrong)
    print('same trial rejects cap',wrong,flush=True)
