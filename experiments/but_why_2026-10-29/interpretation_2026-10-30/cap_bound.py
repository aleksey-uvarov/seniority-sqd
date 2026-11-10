"""Rigorous upper bound on the energy floor of a seniority cap: FCI vector with the left-out seniorities deleted and renormalized (variational).
10o rows validate the bound against the solved floors; 14o rows are the new numbers. No solve, one H application per case."""
import sys, os, numpy as np, json, time
from pathlib import Path
REPO=str(Path(__file__).resolve().parents[3]); os.chdir(REPO); sys.path[:0]=[REPO,REPO+'/experiments']
from sqdlab.config import load_study
from sqdlab.round_states import References
from pyscf.fci import cistring
cases=[('studies/old_adhoc_and_neg/n2_10o_end_to_end_seniority_capped_2026-10-22.toml',k,(8,10)) for k in ('1.10','1.50','2.50')]+[('studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end_seniority_capped_2026-10-21.toml',k,(10,)) for k in ('1.10','1.50','2.50')]
for toml,key,left in cases:
    st=load_study(toml); spec=st.systems[key]; path=spec.fcidump('HF')
    t=time.time(); ref=References(st)(path,key); h=ref.hamiltonian; c=np.asarray(ref.vector).ravel(); c=c/np.linalg.norm(c)
    al=cistring.make_strings(range(h.norb),h.nelec[0]); be=cistring.make_strings(range(h.norb),h.nelec[1])
    pc=np.bitwise_count((al[:,None]^be[None,:]).ravel().astype(np.uint64)).astype(int)
    drop=np.isin(pc,left); q=np.where(drop,c,0.0); wR=float((q**2).sum())
    sig=h.apply(q)
    num=float(q@sig)+(h.ecore-ref.energy)*wR
    print(toml.split('/')[-1][:14],key,'left out seniority',left,'SDs',int(drop.sum()),f'FCI weight {wR:.3e}',f'floor upper bound {1e3*num/(1-wR):.5f} mHa',f'{time.time()-t:.0f}s',flush=True)
