"""Read-through cache for this folder's scripts: reads the module's cache, writes anything new to this folder's cache/. Imported with `from chem_common import *`, run the scripts as files."""
import sys, os, json
from pathlib import Path
import numpy as np, pandas as pd
SCR=Path(__file__).resolve().parent; REPO=SCR.parents[2]; os.chdir(REPO)
sys.path.insert(0,str(REPO/'notebooks'))
import but_why_lib as L
(SCR/'cache').mkdir(exist_ok=True)
_orig=L.cached
def cached(name,compute):
    p=L.OUT/'cache'/f'{name}.npz'
    if p.exists(): return _orig(name,compute)
    q=SCR/'cache'/f'{name}.npz'
    if not q.exists():
        temporary=q.with_name(f'.{q.stem}.{os.getpid()}.tmp.npz'); np.savez_compressed(temporary,**compute()); os.replace(temporary,q)
    with np.load(q) as d: return {k:d[k] for k in d.files}
L.cached=cached
L.ALLOW_EXPENSIVE_COMPUTATION=False
CHEM=1.6e-3
