import json, sys, glob, os
p = sys.argv[1]
recs = [json.loads(l) for l in open(p) if l.strip()]
print("n records", len(recs))
r = recs[0]
def show(d, ind=0, maxlen=160):
    for k, v in d.items():
        if isinstance(v, dict):
            print(" " * ind + f"{k}: dict({len(v)})")
            if ind < 4:
                show(v, ind + 2)
        else:
            s = repr(v)
            if len(s) > maxlen:
                s = s[:maxlen] + "..."
            print(" " * ind + f"{k}: {s}")
show(r)
