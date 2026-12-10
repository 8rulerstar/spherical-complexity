# Evidence check for NOTES 9.2 (cf3 via low_far.sh): cf3.py exits with code 0 on FAIL / "too many splits" (bare SystemExit)
# and skips a strip silently-in-status when Smin<=0, so a DONE line is NOT evidence. The evidence is: for every range,
# exactly the strip lines 0..NS-1 are present, and no FAIL / too many / skip line occurs.  usage: python3 check_strips.py LOG...
import re,sys
allok=True
for fn in sys.argv[1:]:
    L=open(fn).read().splitlines(); cur=None; rng=[]
    for ln in L:
        m=re.match(r'## range (\S+) (\S+) NS=(\d+) QA=(\S+) sign=(\S+)',ln)
        if m: cur=dict(e=(m.group(1),m.group(2)),NS=int(m.group(3)),strips=[]); rng.append(cur); continue
        m=re.match(r'strip (\d+) sign ([-+]\d) e=',ln)
        if m and cur is not None: cur['strips'].append(int(m.group(1)))
    bad=[ln for ln in L if re.search(r'FAIL|too many|skip|Traceback|Error',ln) and not ln.startswith('## range')]
    print(f"# {fn}: {len(rng)} ranges, forbidden lines {len(bad)}")
    for r in rng:
        ok=sorted(r['strips'])==list(range(r['NS']))
        allok&=ok
        print(f"  range {r['e'][0]}..{r['e'][1]} NS={r['NS']} strip lines {len(r['strips'])} complete={ok}")
    allok&=(len(bad)==0) and len(rng)==8
    for b in bad: print("  BAD:",b)
print("# ALL RANGES COMPLETE:",allok); assert allok
