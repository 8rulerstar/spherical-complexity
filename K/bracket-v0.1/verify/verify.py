"""Run all certificates of the paper.  python3 verify.py [--fresh] [--first]
Finished mixtures are stored in results.json and skipped when the same inputs and programs are run again."""
import hashlib, json, os, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath
import certificates as C
import selftest


def name(d):
    return " + ".join("%s q^%s" % (v, k) for k, v in d["xi"].items())


def task(a):
    kind, i, d, arg = a
    xi = {int(k): Fr(v) for k, v in d["xi"].items()}
    if kind == "lower":
        return kind, i, C.lower_piece(xi, d["E0"], *arg)
    if kind == "scalar":
        return kind, i, C.scalar_conditions(xi, d["E0"])
    return kind, i, C.upper(xi, d["E1"], d["b"], d["q"], d["t0"], d["cells"])


def main():
    t = time.time()
    code = b"".join(open(os.path.join(HERE, f), "rb").read() for f in ("certificates.py", "verify.py"))
    tag = hashlib.sha256(code + mpmath.__version__.encode()).hexdigest()[:16]
    path = os.path.join(HERE, "results.json")
    old = {}
    if os.path.exists(path) and "--fresh" not in sys.argv:
        old = json.load(open(path, encoding="utf-8"))
        old = old["mixtures"] if old.get("program") == tag else {}
    models = json.load(open(os.path.join(HERE, "models.json"), encoding="utf-8"))
    if "--first" in sys.argv:
        models = models[:1]
    print("Self-tests")
    good = True
    for n, ok in selftest.run():
        good &= ok
        print("  ok  " if ok else "  FAIL", n)
    key = [hashlib.sha256(json.dumps(d, sort_keys=True).encode()).hexdigest()[:16] for d in models]
    jobs, left = [], {}
    for i, d in enumerate(models):
        if key[i] in old:
            continue
        P = C.lower_pieces({int(k): 1 for k in d["xi"]})
        J = [("scalar", i, d, None), ("upper", i, d, None)] + [("lower", i, d, p) for p in P]
        jobs += J
        left[i] = len(J)
    print("Mixtures: %d, already done: %d" % (len(models), len(models) - len(left)), flush=True)
    res = {i: {"name": name(models[i]), "E0": models[i]["E0"], "E1": models[i]["E1"], "ok": True, "intervals": 0} for i in left}

    def save():
        with open(path + ".tmp", "w", encoding="utf-8") as f:
            json.dump({"program": tag, "mpmath": mpmath.__version__, "mixtures": old}, f, indent=1)
        os.replace(path + ".tmp", path)
    if jobs:
        with Pool() as pool:
            for kind, i, r in pool.imap_unordered(task, jobs, 1):
                e = res[i]
                if kind == "lower":
                    e["ok"] &= r[0]
                    e["intervals"] += r[1]
                    if not r[0]:
                        e["undecided"] = r[2]
                elif kind == "scalar":
                    e["ok"] &= all(r.values())
                    e["conditions_E0"] = r
                else:
                    e["ok"] &= all(r[0].values())
                    e["conditions_E1"], e["Phi_lower_bound"] = r
                left[i] -= 1
                if not left[i]:
                    old[key[i]] = e
                    save()
    fails = 0
    for i in range(len(models)):
        e = old[key[i]]
        fails += not e["ok"]
        print("%s  %-36s rates agree up to E0=%-6s differ at E1=%.4f  Phi>=%.3e  (%d intervals)" % (
            "ok  " if e["ok"] else "FAIL", e["name"], e["E0"], float(Fr(e["E1"])), e["Phi_lower_bound"] * .999, e["intervals"]))
    good &= not fails
    print("%d of %d mixtures verified in %.0f s. %s" % (len(models) - fails, len(models), time.time() - t, "ALL OK" if good else "FAILURES"))
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
