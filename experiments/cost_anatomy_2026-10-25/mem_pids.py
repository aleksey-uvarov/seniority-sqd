import re, sys
from collections import defaultdict
for path in sys.argv[1:]:
    peak = defaultdict(float); first = {}; last = {}; minfree = (101, None)
    for line in open(path):
        m = re.match(r"(\S+ \S+) (\d+)% free \| swap used ([\d.]+)M \| (.*)", line)
        if not m: continue
        t, free, procs = m.group(1), int(m.group(2)), m.group(4)
        if free < minfree[0]: minfree = (free, t)
        for pid, mb in re.findall(r"(\d+):(\d+)M", procs):
            peak[pid] = max(peak[pid], float(mb)); first.setdefault(pid, t); last[pid] = t
    print("==", path, "min free", minfree)
    for pid in sorted(peak, key=lambda p: first[p]):
        if peak[pid] > 1500:
            print(f"{pid:>6} peak {peak[pid]/1024:5.1f} GB  {first[pid][5:16]} -> {last[pid][5:16]}")
