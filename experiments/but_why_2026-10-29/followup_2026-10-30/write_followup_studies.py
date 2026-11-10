"""The two N2 (10e,10o) studies behind the owner's 2026-10-30 questions, copied from the headline block of the capped study (the header below keeps its name at the time, studies/n2_10o_end_to_end.toml); only the marked keys differ.
Question 1: no seniority cap (0-2-4-6-8-10, sector_step 10 so every sector is open from round 2, as 6 does for 0-2-4-6).
Question 3: the capped headline with the subspace-state export at R = 3 and 5, so round 5 of N2 can be analysed (its R = 5 records have no export; replicates 2 and 3 did not exist).
Fresh sweep roots and UCSF caches; existing results are read only."""
from pathlib import Path
REPO = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
source = (REPO / 'studies/old_adhoc_and_neg/n2_10o_end_to_end_seniority_capped_2026-10-22.toml').read_text().splitlines()     # studies/n2_10o_end_to_end.toml until it became the uncapped study on 2026-10-31
HEADLINE = 'spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates'
suffix_line = next(i for i, line in enumerate(source) if line.startswith('suffix = ') and line.strip() == f'suffix = "{HEADLINE}"')
start = max(i for i in range(suffix_line) if source[i] == '[[experiment]]')
end = next(i for i in range(start + 1, len(source)) if source[i].startswith('[[experiment]]') or source[i].startswith('# ── '))
block = '\n'.join(source[start:end]).rstrip() + '\n'
SYSTEMS = '''
[systems."1.50"]
geometry = "1.50"
label = "N$_2$ 1.50 \\\\AA"
nelec = [5, 5]
[systems."1.50".frames]
HF = "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_50_ccpvdz_10o10e_FCIDUMP"

[systems."2.50"]
geometry = "2.50"
label = "N$_2$ 2.50 \\\\AA"
nelec = [5, 5]
[systems."2.50".frames]
HF = "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_2_50_ccpvdz_10o10e_FCIDUMP"
'''

def write(name, senset, sector_step, note):
    root = f'experiments/but_why_2026-10-29/followup_2026-10-30/{name}'
    text = block
    for old, new in [('systems = ["1.10", "1.50", "2.50"]', 'systems = ["1.50", "2.50"]'), ('methods = ["en", "uniform_sectors", "residual_norm"]', 'methods = ["en"]'),
                     ('replicates = 3     # replicates 2 and 3 added 2026-10-26 (owner, manuscript datapoints): exact PT only, R = 3 only, 1e4-1e7; every other cell keeps one', 'replicates = 3'),
                     ('cache_dir = "experiments/N2_sweep_end_to_end_2026-10-22/ucsf_cache"', f'cache_dir = "{root}/ucsf_cache"'),
                     ('[experiment.method_knobs.residual_norm]\namp_access = [false]\n\n', ''), ('senset = "0-2-4-6"', f'senset = "{senset}"'), ('sector_step = 6', f'sector_step = {sector_step}'),
                     ('shots = [10000, 100000, 1000000, 10000000]     # 1e4 added 2026-10-26 (owner): exact PT at R = 3 only', 'shots = [10000000]'),
                     ('max_concurrent = 6     # owner, 2026-10-22: up to 6 main.py at 1e5-1e7 (N2 10o cells are small)', 'max_concurrent = 3')]:
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    (HERE / f'{name}.toml').write_text(f'''# {note}
# Written by write_followup_studies.py: the headline experiment of studies/n2_10o_end_to_end.toml, only the keys named there differ. Not a report study.

[study]
export_subspace_ground_states = true
name = "{name}"
label = "N$_2$ (cc-pVDZ, 10e,10o), {note}"
chem_acc_ha = 0.0016
min_shots = 10000
fixed_conditions = ["N$_2$, cc-pVDZ basis, HF orbitals", "(10e, 10o) active space", "every EN-CSF angle capped at $\\\\pi/4$"]
output_dir = "{root}/report"
sweep_root = "{root}"
name_knobs = ["senset", "angles", "pp_rot"]
held_fixed = {{ rounds = 3, window = 1 }}
{SYSTEMS}
{text}''')

write('n2_10o_no_seniority_cap', '0-2-4-6-8-10', 10, 'headline without a seniority cap (owner question 2026-10-30)')
write('n2_10o_capped_with_export', '0-2-4-6', 6, 'capped headline with the state export, R = 3 and 5, replicates 1-3 (owner question 2026-10-30)')
