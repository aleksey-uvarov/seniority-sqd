"""R4: number of single + double excitations of one M_S = 0 determinant: closed formula and brute force (count strings that
differ from a reference string in 2 or 4 positions; no PyCI: its add_excited_dets call hung in the first version)."""
import sys
sys.dont_write_bytecode = True
from math import comb
from itertools import combinations
import numpy as np
for N, n in ((10, 10), (10, 14), (22, 16)):
    na = N // 2; v = n - na
    formula = 2 * na * v + 2 * comb(na, 2) * comb(v, 2) + (na * v) ** 2
    ref = sum(1 << i for i in range(na))
    strs = np.array([sum(1 << i for i in c) for c in combinations(range(n), na)], dtype=np.int64)
    x = strs ^ ref
    pc = np.zeros(len(strs), dtype=np.int64)
    for i in range(n):
        pc += (x >> i) & 1
    n1, n2 = int((pc == 2).sum()), int((pc == 4).sum())
    brute = 2 * n1 + 2 * n2 + n1 * n1          # (single,0)+(0,single)+(double,0)+(0,double)+(single,single)
    print(f"({N}e,{n}o): n_alpha = n_beta = {na}, virtuals per spin {v}: singles {2 * na * v}, same-spin doubles {2 * comb(na, 2) * comb(v, 2)}, opposite-spin doubles {(na * v) ** 2};"
          f" formula X = {formula}; brute force X = {brute}; whole M_S = 0 space = {comb(n, na) ** 2} determinants", flush=True)
