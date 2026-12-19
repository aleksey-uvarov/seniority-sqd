"""Dry-run driver compatibility and orchestration; no production calculations."""
from dataclasses import replace
import json
import re
import sys
from test_suite.study_data import load_study_or_skip
import pytest
from sqdlab.config import load_study
from sqdlab.sweep import plan,execute,Call,seed_for
from experiments import parameter_sweep_naive_grid_search as driver


def test_pairing_independent_of_directory():
    study=load_study_or_skip('studies/old_adhoc_and_neg/n2_important_reruns.toml')
    exp=next(e for e in study.experiments.values() if e.generate and e.label=='EN-CSF angles')
    calls=plan(study,exp,replicates=[1])
    seeds={c.seed for c in calls if c.stage=='sample' and c.group.startswith('1.10')}
    assert len(seeds)==1
    assert seed_for('n2','1.10',1)!=seed_for('n2','1.10',2)


@pytest.mark.parametrize('name',['old_adhoc_and_neg/n2_important_reruns','old_adhoc_and_neg/fe2s2_important_reruns','old_adhoc_and_neg/h2o_important_reruns','old_adhoc_and_neg/n2_14o_window0-13_growth','old_adhoc_and_neg/fe2s2_22e16o_growth',
                                 'legacy_reference_runs/n2_10o_final_improved_supercharged_end_to_end','legacy_reference_runs/fe2s2_10o_final_improved_supercharged_end_to_end',
                                 'legacy_reference_runs/n2_14o_window0-13_final_improved_supercharged_end_to_end'])
def test_all_declared_argv_parse_in_existing_driver(name,monkeypatch):
    from sqdlab.sweep import knobs_main_no_longer_has
    study=load_study_or_skip(f'studies/{name}.toml')
    planned=0
    for exp in study.experiments.values():
        if not exp.generate or exp.driver!='qsense':continue
        if knobs_main_no_longer_has(exp):
            # an experiment of the growth schedule or a chosen donor source (main.py until 2026-11-17):
            # it loads, and no call is planned for it
            with pytest.raises(ValueError,match='cannot be run again'):plan(study,exp,replicates=[1])
            continue
        planned+=1
        for call in plan(study,exp,replicates=[1]):
            monkeypatch.setattr(sys,'argv',list(call.argv[1:]))
            args=driver.parse_args()
            ranges=driver.build_param_ranges_from_args(args,10)
            assert args.match_seed and args.replicates==1
            assert args.n_jobs>=1
            if call.stage=='sample':
                assert ranges['seed']==[call.seed]
                assert args.export_round_history == (call.method != 'uniform')
    assert planned or 'growth' in name          # the growth studies declare the removed knobs in every experiment


def test_an_experiment_that_declares_a_removed_knob_loads_and_is_not_planned():
    """The stored studies of the pool of pre-built states declare gradual_sector_growth, sector_step or
    en_csf_angle_donor_source: they load with the names and groups their run folders have, and plan() refuses them. The same
    experiment without those declarations is planned (the final studies' admission arm)."""
    from sqdlab.registry import KNOBS, SchemaError, driver_args
    from sqdlab.sweep import knobs_main_no_longer_has
    removed={'gradual_sector_growth','sector_step','en_csf_angle_donor_source'}
    assert {name for name,knob in KNOBS.items() if knob.declared_by_stored_studies}==removed
    assert all(KNOBS[name].legacy and KNOBS[name].encode is None and KNOBS[name].flag is None for name in removed)
    assert KNOBS['sector_step'].check([10])==[10] and KNOBS['gradual_sector_growth'].check([True])==[True]       # a declaration loads
    with pytest.raises(SchemaError,match='legacy knob, read-only'):KNOBS['sector_expansions'].check([2])          # as before
    with pytest.raises(SchemaError,match='cannot be run'):
        driver_args({'shots':(1000,),'rounds':(3,),'csf_space':('0-9',),'ucsf_space':('0-9',),'senset':('0-2',),'angles':('mp2',),
                     'orbene':('auto',),'gradual_sector_growth':(True,)},'en',call='sample_only')
    study=load_study_or_skip('studies/old_adhoc_and_neg/n2_10o_end_to_end.toml')
    old=next(e for e in study.experiments.values() if e.generate and 'sector_step' in e.knobs)
    assert set(knobs_main_no_longer_has(old))<=removed and 'sector_step' in knobs_main_no_longer_has(old)
    with pytest.raises(ValueError,match='which main.py no longer has'):plan(study,old,replicates=[1])
    # its stored samples can still be post-processed: those calls read the samples and pass no sampling knob
    processing=plan(study,old,replicates=[1],processing_only=True)
    assert processing and {c.stage for c in processing}=={'pp'} and all('--from-samples' in c.argv for c in processing)
    assert not {'--gradual-sector-growth','--sector-step','--en-csf-angle-donor-source'}&{a for c in processing for a in c.argv}
    final=load_study_or_skip('studies/legacy_reference_runs/n2_10o_final_improved_supercharged_end_to_end.toml')
    admission=next(e for e in final.experiments.values() if e.generate and 'sector_admission_scorer' in e.knobs)
    assert not knobs_main_no_longer_has(admission) and admission.knobs['initial_sectors']==('0',)
    sample=next(c for c in plan(final,admission,replicates=[1]) if c.stage=='sample')
    assert sample.argv[sample.argv.index('--initial-sectors')+1]=='0'
    assert not {'--gradual-sector-growth','--sector-step','--en-csf-angle-donor-source'}&set(sample.argv)
    # the CSF-span screen stays, for runs over a fixed set of sectors: the screened arms of the 14-orbital final study are planned with it
    screened=load_study_or_skip('studies/legacy_reference_runs/n2_14o_window0-13_final_improved_supercharged_end_to_end.toml')
    fixed=next(e for e in screened.experiments.values() if e.generate and 'csf_span_weight_threshold' in e.knobs)
    assert not knobs_main_no_longer_has(fixed) and KNOBS['csf_span_weight_threshold'].flag=='--csf-span-weight-threshold'
    sample=next(c for c in plan(screened,fixed,replicates=[1]) if c.stage=='sample')
    assert sample.argv[sample.argv.index('--csf-span-weight-threshold')+1]=='1e-12'


def test_manifest_failure_stops_processing(tmp_path):
    study=load_study_or_skip('studies/old_adhoc_and_neg/n2_important_reruns.toml')
    exp=replace(next(e for e in study.experiments.values() if e.generate),path=str(tmp_path))
    marker=tmp_path/'should_not_exist'
    calls=[Call('sample','g',1,'en',(sys.executable,'-c','raise SystemExit(7)'),tmp_path/'sample',7),
           Call('pp','g',1,'en',(sys.executable,'-c',f'open({str(marker)!r},"w").close()'),tmp_path/'pp',7)]
    with pytest.raises(RuntimeError,match='dependent stages stopped'):execute(study,exp,calls)
    record=json.loads((tmp_path/'sweep_manifest.jsonl').read_text())
    assert record['exit_code']==7 and record['seed']==7 and record['start']<=record['end']
    assert not marker.exists()


def test_ucj_force_archives_and_reruns(tmp_path):
    study=load_study_or_skip('studies/old_adhoc_and_neg/h2o_important_reruns.toml')
    exp=replace(next(e for e in study.experiments.values() if e.generate and e.driver=='ucj'),path=str(tmp_path))
    out=tmp_path/'replicate_1';artifact=out/'value'
    call=Call('ucj','g',1,'ucj',(sys.executable,'-c',f'open({str(artifact)!r},"w").write("new")'),out,9)
    execute(study,exp,[call]);artifact.write_text('old')
    execute(study,exp,[call]);assert artifact.read_text()=='old'
    execute(study,exp,[call],force=True)
    assert artifact.read_text()=='new'
    assert next((tmp_path/'_archive').glob('*/replicate_1/value')).read_text()=='old'


def test_ucj_tolerance_forwarded_to_solver(monkeypatch):
    from types import SimpleNamespace
    from experiments import parameter_sweep_standard_sqd as ucj
    commands = []
    def run(argv, **kwargs):
        commands.append(argv)
        return SimpleNamespace(returncode=0, stdout='12\n-1.0\n', stderr='')
    monkeypatch.setattr(ucj.subprocess, 'run', run)
    for tol in (None, 1e-8):
        result = ucj.run_single_experiment('FCIDUMP', None, None, 1000, False, 1,
                                           rotate_orbitals=True, eigensolver_tol=tol)
        assert result['status'] == 'success'
    assert '--eigensolver_tol' not in commands[0]
    argv = commands[1]
    assert float(argv[argv.index('--eigensolver_tol') + 1]) == 1e-8


def test_ucj_resume_uses_current_output_not_old_success(tmp_path):
    study=load_study_or_skip('studies/old_adhoc_and_neg/h2o_important_reruns.toml')
    exp=replace(next(e for e in study.experiments.values() if e.generate and e.driver=='ucj'),path=str(tmp_path))
    out=tmp_path/'replicate_1';artifact=out/'value'
    def call(value):
        return Call('ucj','g',1,'ucj',(sys.executable,'-c',f'open({str(artifact)!r},"w").write({value!r})'),out,9)
    execute(study,exp,[call('A')])
    execute(study,exp,[call('B')])
    assert artifact.read_text()=='B'
    execute(study,exp,[call('A')])
    assert artifact.read_text()=='A'


def test_ucj_interrupted_force_cannot_reuse_previous_success(tmp_path,monkeypatch):
    from sqdlab import sweep
    study=load_study_or_skip('studies/old_adhoc_and_neg/h2o_important_reruns.toml')
    exp=replace(next(e for e in study.experiments.values() if e.generate and e.driver=='ucj'),path=str(tmp_path))
    out=tmp_path/'replicate_1';artifact=out/'value'
    call=Call('ucj','g',1,'ucj',(sys.executable,'-c',f'open({str(artifact)!r},"w").write("complete")'),out,9)
    execute(study,exp,[call])
    real_popen=sweep.subprocess.Popen
    def interrupted(*args,**kwargs):
        if args[0] == call.argv:raise KeyboardInterrupt()
        return real_popen(*args,**kwargs)
    with monkeypatch.context() as patch:
        patch.setattr(sweep.subprocess,'Popen',interrupted)
        with pytest.raises(KeyboardInterrupt):execute(study,exp,[call],force=True)
    assert not artifact.exists()
    execute(study,exp,[call])
    assert artifact.read_text()=='complete'


def test_an_interrupt_stops_the_running_drivers_before_the_sweep_lock_is_released(tmp_path,monkeypatch):
    """A killed or interrupted orchestrator must not leave its drivers, or their children, writing after it releases .sweep.lock."""
    import time
    from sqdlab import sweep
    study=load_study_or_skip('studies/old_adhoc_and_neg/h2o_important_reruns.toml')
    exp=replace(next(e for e in study.experiments.values() if e.generate and e.driver=='ucj'),path=str(tmp_path))
    artifact=tmp_path/'late'
    late_write=f'import time; time.sleep(5); open({str(artifact)!r},"w").write("x")'
    # the driver hands the work to a child, as parameter_sweep_naive_grid_search.py does with main.py: the child must stop too
    driver=f'import subprocess, sys; subprocess.run([sys.executable, "-c", {late_write!r}])'
    call=Call('ucj','g',1,'ucj',(sys.executable,'-c',driver),tmp_path/'replicate_1',9)
    def interrupt_soon(futures):
        time.sleep(1);raise KeyboardInterrupt()
        yield
    monkeypatch.setattr(sweep,'as_completed',interrupt_soon)
    started=time.monotonic()
    with pytest.raises(KeyboardInterrupt):execute(study,exp,[call])
    assert time.monotonic()-started<4          # the driver was terminated, not waited for
    time.sleep(5)
    assert not artifact.exists()


def test_a_sigterm_while_the_sweep_waits_after_an_error_still_stops_the_drivers(tmp_path):
    """An ordinary error lets the running drivers finish under the lock; a real SIGTERM during that wait must stop them (and their children)."""
    import os, signal, threading, time
    from sqdlab import sweep
    study=load_study_or_skip('studies/old_adhoc_and_neg/h2o_important_reruns.toml')
    exp=next(e for e in study.experiments.values() if e.generate and e.driver=='ucj')
    exp=replace(exp,path=str(tmp_path),resources=replace(exp.resources,max_concurrent=2,cores=2))
    artifact=tmp_path/'late'
    late_write=f'import time; time.sleep(4); open({str(artifact)!r},"w").write("x")'
    long=Call('ucj','g',1,'ucj',(sys.executable,'-c',f'import subprocess, sys; subprocess.run([sys.executable, "-c", {late_write!r}])'),tmp_path/'replicate_1',9)
    (tmp_path/'not_a_dir').write_text('')
    broken=Call('ucj','g',2,'ucj',(sys.executable,'-c','pass'),tmp_path/'not_a_dir',10)       # its output cannot be created: an ordinary error
    threading.Timer(1.5,os.kill,(os.getpid(),signal.SIGTERM)).start()
    with pytest.raises(KeyboardInterrupt):execute(study,exp,[long,broken],force=True)
    time.sleep(4)
    assert not artifact.exists()
    import json
    records=[json.loads(l) for l in (tmp_path/'sweep_manifest.jsonl').read_text().splitlines()]
    assert any(r['output']==str(long.output) and r.get('end') for r in records)      # the stopped driver still has its record


def fe2s2_mp2_experiment(tmp_path):
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_important_reruns.toml')
    template = next(e for e in study.experiments.values() if e.driver == 'qsense')
    return study, replace(template, knobs={**template.knobs, 'angles': ('mp2',)}, cache_dir=str(tmp_path))


def test_planner_blocks_the_ffp_sidecar_and_leaves_the_denominator_to_the_toml(tmp_path):
    study, exp = fe2s2_mp2_experiment(tmp_path)
    ffp = 'hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_mo_energy_20260805.npy'
    with pytest.raises(ValueError, match='correlated 1-RDM'):
        plan(study, replace(exp, knobs={**exp.knobs, 'orbene': ('sidecar',), 'orbene_file': (ffp,)}), replicates=[1])
    # no hard-coded Fe2S2 guard: the declared `broken` denominator plans
    calls = plan(study, replace(exp, knobs={**exp.knobs, 'orbene': ('broken',)}), replicates=[1])
    assert {'warmup', 'sample', 'pp'} <= {c.stage for c in calls}
    mp2 = [e for e in study.experiments.values() if e.knobs.get('angles') == ('mp2',)]
    assert mp2 and all(e.knobs['orbene'] == ('broken',) for e in mp2)      # the declared denominator, never a sidecar


def test_warmup_directories_are_named_by_their_knobs(tmp_path):
    study, exp = fe2s2_mp2_experiment(tmp_path)
    calls = plan(study, replace(exp, knobs={**exp.knobs, 'orbene': ('broken',)}), replicates=[1])
    for call in (c for c in calls if c.stage == 'warmup'):
        assert call.output.parent.name == '_cache_warmup'
        assert not re.search(r'[0-9a-f]{12}', call.output.name)
        assert call.output.name.startswith('fe2s2_10e10o_casscf_FCIDUMP_20260805_')
        assert 'angles-mp2' in call.output.name and 'orbene-broken' in call.output.name


def test_dry_run_summary_has_no_fe2s2_estimate(capsys):
    study = load_study_or_skip('studies/old_adhoc_and_neg/n2_important_reruns.toml')
    exp = next(e for e in study.experiments.values() if e.generate and e.driver == 'qsense')
    execute(study, exp, plan(study, exp, replicates=[1]), dry_run=True)
    summary = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert set(summary) == {'calls'}


def test_a_declared_angle_cap_magnitude_keys_the_warmup_and_reaches_every_driver_call(tmp_path):
    """en_csf_angle_cap_magnitude (main.py --en_csf_angle_cap_magnitude): its own UCSF cache key and warm-up directory, and
    the flag in every warm-up and sampling call; undeclared, none of it (the default pi/4 keeps every key)."""
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_10o_end_to_end.toml')
    exp = next(e for e in study.experiments.values() if e.name.endswith('_spin_all_states_from_round1'))     # a fixed set of sectors
    default = plan(study, replace(exp, cache_dir=str(tmp_path)), replicates=[1])
    sixth = plan(study, replace(exp, knobs={**exp.knobs, 'en_csf_angle_cap_magnitude': ('sixth_pi',)}, cache_dir=str(tmp_path)),
                 replicates=[1])
    [w0], [w6] = ([c for c in calls if c.stage == 'warmup'] for calls in (default, sixth))
    assert w6.cache_key != w0.cache_key
    assert 'anglecap-sixth_pi' in w6.output.name and 'anglecap' not in w0.output.name
    for call in (c for c in sixth if c.stage in ('warmup', 'sample')):
        assert call.argv[call.argv.index('--en-csf-angle-cap-magnitude') + 1] == 'sixth_pi'
    assert not any('--en-csf-angle-cap-magnitude' in c.argv for c in default)


def test_a_declared_pair_order_keys_the_warmup_and_reaches_the_driver_calls_that_build_states(tmp_path):
    """pair_order (main.py --ucsf_pair_excitation_order): its own UCSF cache key and warm-up directory, the flag in every warm-up
    and sampling call and in no post-processing call."""
    from sqdlab.registry import DEFAULT_PAIR_ORDER, PAIR_ORDERS
    from ucsf_pair_excitation_orders import SELECT_IA_PAIRS_ENERGY_LOOP_ORDER, UCSF_PAIR_EXCITATION_ORDERS
    # sqdlab's order of a record or a study without one is the energy loop's (main.py's default until 2026-11-19)
    assert PAIR_ORDERS == tuple(UCSF_PAIR_EXCITATION_ORDERS) and DEFAULT_PAIR_ORDER == SELECT_IA_PAIRS_ENERGY_LOOP_ORDER
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_10o_end_to_end.toml')
    exp = next(e for e in study.experiments.values() if e.name.endswith('_spin_all_states_from_round1'))
    default = plan(study, replace(exp, cache_dir=str(tmp_path)), replicates=[1])
    fermi = plan(study, replace(exp, knobs={**exp.knobs, 'pair_order': ('fermi_level_distance',)}, cache_dir=str(tmp_path)),
                 replicates=[1])
    [w0], [wf] = ([c for c in calls if c.stage == 'warmup'] for calls in (default, fermi))
    assert wf.cache_key != w0.cache_key and 'pairorder-fermi_level_distance' in wf.output.name and 'pairorder' not in w0.output.name
    for call in (c for c in fermi if c.stage in ('warmup', 'sample')):
        assert call.argv[call.argv.index('--ucsf-pair-excitation-order') + 1] == 'fermi_level_distance'
    assert not any('--ucsf-pair-excitation-order' in c.argv for c in fermi if c.stage == 'pp')
    assert not any('--ucsf-pair-excitation-order' in c.argv for c in default)


def test_sector_admission_warms_up_its_seed_stage_once_per_seed_entry(tmp_path):
    """A run with sector admission builds only its seed's states before round 1 (every other state when its sector is admitted):
    one warm-up per seed entry, the cell's own sampling call stopped at its UCSF cache entry, with --nparal 1 as the runs."""
    study = load_study_or_skip('studies/legacy_reference_runs/fe2s2_10o_final_improved_supercharged_end_to_end.toml')
    exp = next(e for e in study.experiments.values() if e.generate and 'sector_admission_scorer' in e.knobs)
    calls = plan(study, replace(exp, cache_dir=str(tmp_path)), replicates=[1])
    assert {c.stage for c in calls} == {'warmup', 'sample', 'pp'}
    warmups = [c for c in calls if c.stage == 'warmup']
    assert len(warmups) == len({c.cache_key for c in warmups}) >= 1
    scorers = {c.argv[c.argv.index('--sector-admission-scorer') + 1] for c in calls if c.stage == 'sample'}
    for warm in warmups:
        assert warm.output.parent.name == '_cache_warmup' and '_seed_' in warm.output.name
        assert '--build-the-ucsf-cache-entry-only' in warm.argv and '--sample-only' in warm.argv
        assert warm.argv[warm.argv.index('--nparal') + 1] == '1'
        assert warm.argv[warm.argv.index('--sector-admission-scorer') + 1].split(',')[0] in {v.split(',')[0] for v in scorers}


def test_ucj_pooled_strings_forwarded_to_solver_and_written_in_the_record(monkeypatch):
    from types import SimpleNamespace
    from experiments import parameter_sweep_standard_sqd as ucj
    commands = []
    def run(argv, **kwargs):
        commands.append(argv)
        return SimpleNamespace(returncode=0, stdout='38\n900\n-1.0\n', stderr='')
    monkeypatch.setattr(ucj.subprocess, 'run', run)
    for pooled in (False, True):
        assert ucj.run_single_experiment('FCIDUMP', None, None, 1000, True, 3, pool_alpha_and_beta_strings=pooled)['status'] == 'success'
    assert '--pool_alpha_and_beta_strings' not in commands[0] and '--pool_alpha_and_beta_strings' in commands[1]
    assert [a for a in commands[1] if a != '--pool_alpha_and_beta_strings'] == commands[0]
    with pytest.raises(ValueError, match='needs split_spins'):
        ucj.run_single_experiment('FCIDUMP', None, None, 1000, False, 3, pool_alpha_and_beta_strings=True)


def test_ucj_driver_refuses_pooled_strings_with_split_spins_off_and_records_the_setting(tmp_path):
    import subprocess
    import pandas as pd
    driver_path = 'experiments/parameter_sweep_standard_sqd.py'
    done = subprocess.run([sys.executable, driver_path, 'FCIDUMP', '--output_dir', str(tmp_path), '--split-spins', 'false,true',
                           '--pool-alpha-and-beta-strings', 'true'], capture_output=True, text=True)
    assert done.returncode == 2 and 'needs --split-spins true' in done.stderr
    fcidump = 'hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP'
    if not __import__('os').path.exists(fcidump.replace('_FCIDUMP', '_t1.txt')):
        pytest.skip('N2 CCSD amplitudes not on disk')
    for pooled in ('false', 'true'):
        out = tmp_path / pooled
        # 1e4 shots: at 1e2 the 4 x 4 pooled space of this seed is one where the 8-root Davidson does not converge (2026-11-25)
        done = subprocess.run([sys.executable, driver_path, fcidump, '--output_dir', str(out), '--shots', '10000', '--reps', '3',
                               '--split-spins', 'true', '--rotate-orbitals', 'false', '--seed', '629624156', '--eigensolver-tol', '1e-08',
                               '--pool-alpha-and-beta-strings', pooled, '--sequential'], capture_output=True, text=True)
        assert done.returncode == 0, done.stdout[-2000:] + done.stderr[-2000:]
        (csv,) = out.glob('Results_*_stretch/standard_sqd_results_*.csv')
        row = pd.read_csv(csv).iloc[0]
        assert bool(row.pool_alpha_and_beta_strings) == (pooled == 'true') and row.status == 'success'
