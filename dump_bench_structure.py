import json, numpy as np

d = json.load(open('docs/benchmark/results.json'))
for k, v in d.items():
    nms = sorted(int(x) for x in v.keys())
    sample = v[str(nms[0])]
    fields = {fk: type(fv).__name__ for fk, fv in sample.items()}
    print(f"{k:16s}  nm={nms}  fields={list(fields.keys())}")

print()
print("=== Timing data per benchmark ===")
for k in d.keys():
    v = d[k]
    nms = sorted(int(x) for x in v.keys())
    # find timing fields
    sample = v[str(nms[0])]
    t_keys = [fk for fk in sample if 'median' in fk]
    for tk in t_keys:
        vals = [(nm, v[str(nm)][tk]) for nm in nms if tk in v[str(nm)]]
        print(f"  {k}/{tk}: " + "  ".join(f"nm={nm}:{val:.2f}ms" for nm,val in vals))
