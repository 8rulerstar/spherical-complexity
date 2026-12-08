"""Retuned weak-field decoder with finite-pressure parameters at its actual temperature."""
from pathlib import Path
from flint import arb as A
import importlib.util
root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('weak_field_proof',root/'energy-neighbors'/'certify.py')
weak=importlib.util.module_from_spec(spec);spec.loader.exec_module(weak)
rows=[['.760','5.30544','.351002','.537821','.0362564','.000340615','.50509','2.09404','.35869255451929','1.67567610569261'],
['.762','7.41726','.235377','.421557','.0161097','.000234840','.523831','2.40642','.36614549445330','1.69668308938785']]
for row,upper,lower,cap,bad in zip(rows,['.025280199257','.013012100563'],['.025279959406','.013011760055'],['.025250624','.013003468'],['.0252499','.0130029']):
    val=weak.compute(row,A(upper));lo=weak.compute(row,A(lower))
    assert val['upper']<A(cap) and lo['upper']>A(bad)
    print(row[0],'thermal upper',upper,'rich debit',val['credit'],'rich upper',val['rich'],'deficient upper',val['rare'],'stable upper',val['upper'])
    print('incorrect bound on trial',bad,'fails with trial lower',lo['upper'])
