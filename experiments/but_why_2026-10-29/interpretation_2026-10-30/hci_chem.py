from chem_common import *
from sqdlab.baselines import hci_state
from sqdlab.round_states import file_hash
from sqdlab.layout import REPO_ROOT
out=[]
def run(s,seed,eps):
    spec=s.study.systems[s.key]; settings=s.study.sections['benchmark']['hci']
    d=hci_state(REPO_ROOT/s.fcidump,spec,settings,seed,eps)
    st=s.state(d['alpha'],d['beta'],d['coefficients'],d['energy'])
    x=s.diagnostics(st)
    return dict(system=s.name,seed=seed,eps=eps,dim=x['dim'],err_mHa=1e3*x['energy_error'],S2=x['spin_square'],F=x['fidelity'],miss=1-x['captured_weight'])
for name,seeds in [('N2 10o 1.50',['hf']),('N2 10o 2.50',['hf']),('Fe2S2 10o',['af','hf'])]:
    s=L.load_system(name)
    for seed in seeds:
        rows=[run(s,seed,e) for e in np.geomspace((3e-3 if name.startswith('N2') else 6e-4),(5e-4 if name.startswith('N2') else 8e-5),28)]
        t=pd.DataFrame(rows).sort_values('eps',ascending=False)
        out.append(t)
        print(t.to_string(float_format=lambda v:f'{v:.5g}',index=False))
pd.concat(out).to_csv(SCR/'hci_chem_scan.csv',index=False)
