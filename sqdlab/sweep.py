"""Run declared experiments through the existing, validated sweep drivers.

python -m sqdlab.sweep studies/n2.toml <experiment substring> --dry-run
python -m sqdlab.sweep studies/n2.toml --all [--regenerate-extended-cut]

--all skips the experiments with extended_cut = true (not in the manuscript); they run when named or with the flag.
"""
from __future__ import annotations
import argparse
from collections.abc import Iterable, Iterator, Sequence
from contextlib import ExitStack, contextmanager
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, replace
from datetime import datetime, timezone
import fcntl
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import re
import shlex
import signal
import subprocess
import sys
import threading
import time
from types import FrameType
from typing import Any, NoReturn
import uuid

from .config import Experiment, Study, load_study
from .layout import REPO_ROOT, DRIVER, UCJ_DRIVER, method_dir, samples_dir, pp_dir, ucj_replicate_dir
from .registry import DEFAULT_PAIR_ORDER, KNOBS, applicable_knobs, driver_args, ucj_driver_args, parse_space, parse_senset, is_contiguous

THREAD_VARS = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
               'NUMEXPR_NUM_THREADS', 'PYCI_NUM_THREADS', 'NUMBA_NUM_THREADS')


def seed_for(salt: str, system: str, replicate: int) -> int:
    """The seed of a system's replicate: the same for every method and knob, whatever the directory and group names."""
    text = json.dumps([salt, system, replicate], separators=(',', ':'))
    return int.from_bytes(hashlib.sha256(text.encode()).digest()[:4], 'big')


@dataclass(frozen=True)
class Call:
    """One driver call of a sweep: its stage, cell, argv, output folder and seed; a warm-up's also its UCSF cache key (under
    sector admission the seed entry's name, ``seed_entry:<name>``)."""
    stage: str
    group: str
    replicate: int
    method: str
    argv: tuple[str, ...]
    output: Path
    seed: int
    cache_key: str | None = None


def cache_key(fcidump: Path, values: dict[str, Any]) -> str:
    """The UCSF cache key main.py would use for these knob values, built with the cache module's own key functions."""
    import csf_ucsf_cache as cache
    from main import _resolve_sidecar_path
    from fcidump_orbene import validate_sidecar_source
    header = fcidump.read_text()[:4096]
    meta = {k.upper(): int(v) for k, v in re.findall(r'\b(NORB|NELEC)\s*=\s*(\d+)', header, re.I)}
    lo, hi = parse_space(values['csf_space'])
    ulo, uhi = parse_space(values['ucsf_space'])
    sens = list(parse_senset(values['senset']))
    _, fields = cache.csf_cache_key(cache.file_fingerprint(str(fcidump)), meta['NELEC'], meta['NORB'], lo, hi,
                                    None if is_contiguous(values['senset']) else sens, sens[-1], fcidump.stem)
    angle = values['angles']
    orbene = values['orbene']
    theta = None
    sidecar = None
    if angle == 'en-csf':
        theta = values.get('theta_ref', 'max')
        if theta == 'max':
            theta = min(2 * (hi - lo + 1) - (meta['NELEC'] - 2 * lo), meta['NELEC'] - 2 * lo)
        elif theta != 'hf':
            theta = int(theta)
        if values.get('theta_ref_determinant'):
            from seed_reference_determinant import parse
            max_unpaired = min(2 * (hi - lo + 1) - (meta['NELEC'] - 2 * lo), meta['NELEC'] - 2 * lo)
            reference = parse(values['theta_ref_determinant'], meta['NORB'], meta['NELEC'], lo, hi,
                              range(0, max_unpaired + 1, 2))
            theta = 'det_' + reference.text_over_every_orbital
    if angle == 'mp2' and orbene in ('auto', 'sidecar'):
        explicit = values.get('orbene_file')
        sidecar = _resolve_sidecar_path(str(fcidump), str(REPO_ROOT / explicit) if explicit else None)
        if orbene == 'sidecar' and sidecar is None:
            raise FileNotFoundError(f'Orbital-energy sidecar for {fcidump}')
        if sidecar is not None:
            validate_sidecar_source(sidecar)
    return cache.ucsf_cache_key(fields, orbene, cache.file_fingerprint(sidecar) if sidecar else None, ulo, uhi,
                                values.get('mp2_thrsh', 0.), values.get('avo', False), fcidump.stem, angle, theta,
                                values.get('supplement_mp2', False), values.get('csf_span_weight_threshold'),
                                en_csf_angle_cap_magnitude=values.get('en_csf_angle_cap_magnitude'),
                                ucsf_pair_excitation_order=values.get('pair_order', DEFAULT_PAIR_ORDER))[0]


# with the UCSF-key knobs, the knobs that name an admission run's seed entry
# a seed determinant goes by its name (one per determinant within a study); the determinant rides along
SEED_ENTRY_KNOBS = ('initial_sectors', 'seed_reference_name')


def seed_stage_warmups(molecule: Path, knobs: dict[str, Any], method: str, root: Path, cache_dir: Path) -> list[Call]:
    """The warm-ups of a cell with sector admission: per combination of its seed-entry knobs, the cell's own sampling call (its
    first value of every other knob) stopped once its UCSF cache entry exists (main.py --build_the_ucsf_cache_entry_only).

    The entry's key is main.py's to compute: a warm-up of a cached entry finds it and stops within seconds. ``--nparal 1``, as
    the runs themselves."""
    entry_knobs = {name: knobs.get(name, k.defaults()) for name, k in KNOBS.items() if k.ucsf_key or name in SEED_ENTRY_KNOBS}
    entry_knobs = {name: values for name, values in entry_knobs.items() if values}
    first_values = {name: tuple(values)[:1] for name, values in knobs.items()}
    warmups = []
    for values in product(*entry_knobs.values()):
        fixed = dict(zip(entry_knobs, values))
        name = '_'.join([Path(molecule).name, 'seed', *(KNOBS[n].name_token(v) for n, v in fixed.items())])
        warm = applicable_knobs({**first_values, **{n: (v,) for n, v in fixed.items()}}, method)
        out = root / '_cache_warmup' / name
        argv = [sys.executable, str(DRIVER), '--molecule-input', str(molecule),
                *driver_args(warm, method, call='sample_only'), '--sample-only', '--build-the-ucsf-cache-entry-only',
                '--cache-dir', str(cache_dir), '--output-dir', str(out), '--seed', '42', '--match-seed', '--n-jobs', '1',
                '--nparal', '1']
        warmups.append(Call('warmup', '', 0, method, tuple(argv), out, 42, f'seed_entry:{name}'))
    return warmups


def knobs_main_no_longer_has(exp: Experiment) -> list[str]:
    """The knobs ``exp`` declares whose main.py option is gone (``Knob.declared_by_stored_studies``), in registry order."""
    if exp.driver != 'qsense':
        return []
    declared = {name for layer in (exp.knobs, *exp.method_knobs.values(), exp.post or {}) for name in layer}
    return [name for name, knob in KNOBS.items() if name in declared and knob.declared_by_stored_studies]


def plan(study: Study, exp: Experiment, *, replicates: Iterable[int] | None = None, only: Sequence[str] | None = None,
         processing_only: bool = False) -> list[Call]:
    """The driver calls of ``exp``: warm-ups, then per group, method and replicate the sampling call and, with ``post``, its processing.

    ``processing_only``: the post-processing calls alone, all that an experiment declaring a knob main.py no longer has can run."""
    if not exp.generate:
        raise ValueError(f'{exp.name} is legacy data; select a generation recipe')
    removed = knobs_main_no_longer_has(exp)
    if removed and not (processing_only and exp.post is not None):
        raise ValueError(f'{exp.name} declares {removed}, which main.py no longer has (removed 2026-11-18 with the pool of '
                         'pre-built states: the growth schedule, the donor source). Its stored records '
                         'load and report; it cannot be run again'
                         + (' (its stored samples can still be post-processed: --stage pp)' if exp.post is not None else ''))
    calls = []
    warmups = {}
    names = {}
    undeclared_pair_order = False
    root = REPO_ROOT / exp.path
    reps = exp.replicates if replicates is None else tuple(replicates)
    if set(reps) - set(exp.replicates):
        raise ValueError('Requested replicates must be declared in the experiment')
    cores = exp.resources.cores or os.cpu_count() or 1
    concurrency = min(exp.resources.max_concurrent or max(1, len(exp.methods)), cores)

    def jobs(stage: str, method: str) -> int:
        """The jobs of one call: its declared jobs, at most the cores left to each concurrent call."""
        return min(exp.resources.jobs_for(stage, method), max(1, cores // concurrency))
    for group in exp.groups:
        molecule = REPO_ROOT / study.systems[group.system].fcidump(exp.frame)
        for method in exp.methods if exp.driver == 'qsense' else ('ucj',):
            if only and not any(token in group.name or token == method for token in only):
                continue
            knobs = applicable_knobs(exp.cell_knobs(group, method), method) if exp.driver == 'qsense' else exp.knobs
            if exp.driver == 'qsense' and not processing_only and 'pair_order' not in knobs:
                undeclared_pair_order = True
            # under sector admission only the seed's states are built before round 1: one warm-up per seed entry
            if exp.driver == 'qsense' and not processing_only and knobs.get('sector_admission_scorer'):
                for warmup in seed_stage_warmups(molecule, knobs, method, root, REPO_ROOT / exp.cache_dir):
                    warmups.setdefault(warmup.cache_key, replace(warmup, group=group.name))
            if exp.driver == 'qsense' and not processing_only and not knobs.get('sector_admission_scorer'):
                cache_knobs = {name: knobs.get(name, k.defaults()) for name, k in KNOBS.items() if k.ucsf_key}
                cache_knobs = {k: v for k, v in cache_knobs.items() if v}
                for vals in product(*cache_knobs.values()):
                    fixed = dict(zip(cache_knobs, vals))
                    key = cache_key(molecule, fixed)
                    cache_path = REPO_ROOT / exp.cache_dir / key
                    if key not in warmups and not (cache_path / 'manifest.json').is_file():
                        warm = {name: (value,) for name, value in fixed.items()}
                        # the smallest budget, so a warm-up fails where a real run would; for a threshold-ended run, its smallest b
                        warm['shots'] = (min(knobs['shots'] if 'shots' in knobs else knobs['shots_per_round_policy_fixed_shots']),)
                        warm = applicable_knobs(warm, 'uniform')
                        # named by the molecule file and the cache-keying knobs, like an experiment
                        name = '_'.join([Path(molecule).name, *(KNOBS[n].name_token(v) for n, v in fixed.items())])
                        if names.setdefault(name, key) != key:
                            raise ValueError(f'Warm-up directory name {name!r} is shared by two UCSF cache keys; '
                                             'the molecule files have the same base name')
                        out = root / '_cache_warmup' / name
                        argv = [sys.executable, str(DRIVER), '--molecule-input', str(molecule),
                                *driver_args(warm, 'uniform', call='sample_only'), '--sample-only',
                                '--cache-dir', str(REPO_ROOT / exp.cache_dir), '--output-dir', str(out),
                                '--seed', '42', '--match-seed', '--n-jobs', '1', '--nparal', str(cores),
                                '--export-pair-amplitudes']
                        warmups[key] = Call('warmup', group.name, 0, 'uniform', tuple(argv), out, 42, key)
            for rep in reps:
                seed = seed_for(exp.seed_salt, group.system, rep)
                if exp.driver == 'ucj':
                    out = ucj_replicate_dir(root, group.name, rep)
                    argv = [sys.executable, str(UCJ_DRIVER), str(molecule), *ucj_driver_args(knobs),
                            '--output_dir', str(out), '--seed', str(seed), '--n-jobs', str(jobs('ucj', 'ucj'))]
                    calls.append(Call('ucj', group.name, rep, method, tuple(argv), out, seed))
                    continue
                out = method_dir(root, group.name, rep, method)
                mode = 'sample_only' if exp.post is not None else 'full'
                if not processing_only:
                    argv = [sys.executable, str(DRIVER), '--molecule-input', str(molecule),
                            *driver_args(knobs, method, call=mode), '--output-dir', str(out),
                            '--cache-dir', str(REPO_ROOT / exp.cache_dir), '--seed', str(seed), '--match-seed',
                            '--export-allocation', '--n-jobs', str(jobs('sampling', method)), '--nparal', '1']
                    if mode == 'sample_only':
                        argv.append('--sample-only')
                    if method != 'uniform':
                        argv.append('--export-round-history')
                    if exp.export_subspace_ground_states:
                        argv.append('--export-subspace-ground-states')
                    calls.append(Call('sample' if exp.post is not None else 'full', group.name, rep, method, tuple(argv), out, seed))
                if exp.post is not None:
                    samples = samples_dir(root, group.name, rep, method, molecule)
                    out = pp_dir(samples, exp.pp_label)
                    argv = [sys.executable, str(DRIVER), '--molecule-input', str(molecule),
                            *driver_args(knobs, method, call='processing'), '--from-samples',
                            '--jsonl-dir', str(samples), '--sds-dir', str(samples), '--output-dir', str(out),
                            '--seed', str(seed), '--match-seed', '--n-jobs', str(jobs('processing', method)), '--nparal', '1']
                    if exp.export_subspace_ground_states:
                        argv.append('--export-subspace-ground-states')
                    calls.append(Call('pp', group.name, rep, method, tuple(argv), out, seed))
    if undeclared_pair_order:
        print(undeclared_pair_order_warning(study, exp), file=sys.stderr)
    return [*warmups.values(), *calls]


def undeclared_pair_order_warning(study: Study, exp: Experiment) -> str:
    """The warning of an experiment that declares no pair order: its runs get the driver's fallback (behaviour unchanged)."""
    return (f"WARNING: {study.name}/{exp.name} declares no pair_order (main.py --ucsf_pair_excitation_order): its runs fall "
            f"back to {DEFAULT_PAIR_ORDER}, the dense energy-loop order (review 2026-12-04, D5). Every study declares its "
            "pair order.")


def utcnow() -> str:
    """The current UTC time in ISO format."""
    return datetime.now(timezone.utc).isoformat()


class Drivers:
    """The driver processes of a sweep, each in its own process group so that ``stop`` reaches main.py and its workers.

    Once stopping, no new driver starts, and a worker still waiting to start one never does."""
    def __init__(self) -> None:
        self.lock = threading.Lock()
        self.running: set[subprocess.Popen] = set()
        self.stopping = False

    def start(self, argv: Sequence[str], **kwargs: Any) -> subprocess.Popen | None:
        """Start a driver in a new session; None once stopping."""
        with self.lock:
            if self.stopping:
                return None
            proc = subprocess.Popen(argv, start_new_session=True, **kwargs)
            self.running.add(proc)
            return proc

    def finished(self, proc: subprocess.Popen) -> None:
        """Forget a driver that has exited."""
        with self.lock:
            self.running.discard(proc)

    def stop(self, grace: float = 30) -> None:
        """SIGTERM every running driver's group, SIGKILL what is left after ``grace`` seconds; returns when all have exited.

        Further interrupts are held off meanwhile, so a second Ctrl-C cannot leave a group running."""
        with interrupts_held():
            with self.lock:
                self.stopping = True
                procs = list(self.running)
            if procs:
                print(f'Stopping {len(procs)} running driver(s) and their children ...', file=sys.stderr)
            for proc in procs:
                signal_group(proc, signal.SIGTERM)
            deadline = time.monotonic() + grace
            for proc in procs:
                try:
                    proc.wait(timeout=max(0., deadline - time.monotonic()))
                except subprocess.TimeoutExpired:
                    pass
                signal_group(proc, signal.SIGKILL)      # the driver's children too, whether or not the driver exited
                proc.wait()


def signal_group(proc: subprocess.Popen, signum: int) -> None:
    """Send ``signum`` to a driver's whole process group."""
    try:
        os.killpg(proc.pid, signum)
    except ProcessLookupError:
        pass      # the whole group has exited


INTERRUPTS = (signal.SIGINT, signal.SIGTERM, signal.SIGHUP)


@contextmanager
def interrupts_held() -> Iterator[None]:
    """Block the interrupting signals in the main thread for the duration (they are delivered afterwards)."""
    main = threading.current_thread() is threading.main_thread()
    if main:
        signal.pthread_sigmask(signal.SIG_BLOCK, INTERRUPTS)
    try:
        yield
    finally:
        if main:
            signal.pthread_sigmask(signal.SIG_UNBLOCK, INTERRUPTS)


@contextmanager
def signals_as_interrupt() -> Iterator[None]:
    """In the main thread, SIGTERM and SIGHUP take the Ctrl-C path for the duration: queued calls cancelled, running drivers stopped.

    The drivers run in their own sessions and do not get the terminal's SIGHUP; the previous handlers are restored afterwards."""
    if threading.current_thread() is not threading.main_thread():
        yield
        return

    def interrupt(signum: int, frame: FrameType | None) -> NoReturn:
        raise KeyboardInterrupt(f'signal {signum}')
    previous = {signum: signal.signal(signum, interrupt) for signum in (signal.SIGTERM, signal.SIGHUP)}
    try:
        yield
    finally:
        for signum, handler in previous.items():
            signal.signal(signum, handler)


def execute(study: Study, exp: Experiment, calls: list[Call], *, dry_run: bool = False, force: bool = False) -> None:
    """Run ``calls`` stage by stage under the experiment's sweep lock, each recorded in sweep_manifest.jsonl; ``dry_run`` prints them."""
    if dry_run:
        for call in calls:
            print(f'[{call.stage}] {shlex.join(call.argv)}')
        counts = {stage: sum(c.stage == stage for c in calls) for stage in ('warmup', 'sample', 'pp', 'full', 'ucj')}
        print(json.dumps({'calls': counts}))
        return
    root = REPO_ROOT / exp.path
    root.mkdir(parents=True, exist_ok=True)
    with (root / '.sweep.lock').open('a') as lock, signals_as_interrupt():
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f'Another sweep is writing {root}') from None
        commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO_ROOT, text=True).strip()
        dirty = bool(subprocess.check_output(['git', 'status', '--porcelain', '--untracked-files=no'], cwd=REPO_ROOT))
        if dirty:
            print('Warning: working tree is dirty; recorded in sweep_manifest.jsonl.', file=sys.stderr)
        manifest = root / 'sweep_manifest.jsonl'
        previous = []
        if manifest.exists():
            for line in manifest.read_text().splitlines():
                try:
                    previous.append(json.loads(line))
                except json.JSONDecodeError:
                    pass
        latest_ucj = {}
        for record in previous:
            if record.get('stage') != 'ucj':
                continue
            output = record.get('output')
            if output is None and '--output_dir' in record.get('argv', []):
                output = record['argv'][record['argv'].index('--output_dir') + 1]
            if output is not None:
                latest_ucj[output] = record
        env = {**os.environ, **{k: '1' for k in THREAD_VARS}}
        drivers = Drivers()      # the drivers in flight: stopped before the sweep lock is released, so no orphan keeps writing unlocked
        manifest_lock = threading.Lock()      # one record per line from the worker threads

        def run(call: Call) -> tuple[Call, dict[str, Any]]:
            """Run one call (a warm-up under the cache's warm-up lock) and append its record to the manifest."""
            call.output.mkdir(parents=True, exist_ok=True)
            log = root / f'{call.stage}_{uuid.uuid4().hex}.log'
            record = {'stage': call.stage, 'group': call.group, 'replicate': call.replicate, 'method': call.method,
                      'seed': call.seed, 'argv': list(call.argv), 'output': str(call.output),
                      'git_commit': commit, 'dirty': dirty, 'start': utcnow(), 'log': str(log)}
            with ExitStack() as stack, log.open('w') as fh:
                if call.stage == 'warmup':
                    cache_dir = REPO_ROOT / exp.cache_dir
                    cache_dir.mkdir(parents=True, exist_ok=True)
                    cache_lock = stack.enter_context((cache_dir / '.warmup.lock').open('a'))
                    fcntl.flock(cache_lock, fcntl.LOCK_EX)
                try:
                    proc = drivers.start(call.argv, cwd=REPO_ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT)
                except OSError as exc:
                    fh.write(str(exc))
                    proc = None
                    code = 127
                else:
                    code = None              # not started: the sweep was stopping
                    if proc is not None:
                        try:
                            code = proc.wait()
                        finally:
                            drivers.finished(proc)
            record = {**record, 'end': utcnow(), 'exit_code': code}
            with manifest_lock, manifest.open('a') as fh:
                fh.write(json.dumps(record) + '\n')      # written as the driver ends, collected or not
            return call, record
        workers = min(exp.resources.max_concurrent or max(1, len(exp.methods)), exp.resources.cores or os.cpu_count() or 1)
        for stage in ('warmup', 'sample', 'full', 'pp', 'ucj'):
            stage_calls = [c for c in calls if c.stage == stage]
            if stage == 'ucj':
                if not force:
                    stage_calls = [c for c in stage_calls if
                                   latest_ucj.get(str(c.output), {}).get('exit_code') != 0 or
                                   tuple(latest_ucj.get(str(c.output), {}).get('argv', [])) != c.argv or
                                   not c.output.exists()]
                # the UCJ wrapper appends CSVs: a failed or forced attempt gets a fresh directory, never an extra replicate
                for c in stage_calls:
                    # the old success is invalidated first: an interrupted attempt must never look completed
                    with manifest.open('a') as fh:
                        fh.write(json.dumps({'stage': 'ucj', 'argv': list(c.argv), 'output': str(c.output),
                                             'start': utcnow(), 'exit_code': None}) + '\n')
                        fh.flush()
                        os.fsync(fh.fileno())
                    if c.output.exists():
                        archive = root / '_archive' / uuid.uuid4().hex / c.output.relative_to(root)
                        archive.parent.mkdir(parents=True, exist_ok=True)
                        c.output.rename(archive)
            failed = []
            try:
                with ThreadPoolExecutor(max_workers=1 if stage == 'warmup' else workers) as pool:
                    try:
                        futures = [pool.submit(run, c) for c in stage_calls]
                        for future in as_completed(futures):
                            call, record = future.result()
                            print(f"{stage}: {call.group}/{call.replicate}/{call.method}: exit {record['exit_code']}")
                            if exp.stage_outputs:
                                subprocess.run(['git', 'add', '-f', '--', str(call.output), str(manifest)], cwd=REPO_ROOT, check=True)
                            if record['exit_code']:
                                failed.append(record['log'])
                    except BaseException as exc:
                        pool.shutdown(wait=False, cancel_futures=True)     # neither an interrupt nor an error starts the queued calls
                        if not isinstance(exc, Exception):
                            drivers.stop()  # an interrupt stops the running drivers; after an error they finish under the lock
                        raise
            except KeyboardInterrupt:
                drivers.stop()      # also an interrupt while the pool waits for the running drivers after an error: none outlives the lock
                raise
            if failed:
                raise RuntimeError(f'{stage} failed; dependent stages stopped. Logs: {failed}')


def main(argv: list[str] | None = None) -> None:
    """The command line (the module docstring)."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study')
    parser.add_argument('experiment', nargs='?')
    parser.add_argument('--all', action='store_true',
                        help='Run every generatable experiment outside the extended cut, in declaration order')
    parser.add_argument('--regenerate-extended-cut', action='store_true',
                        help='With --all, also run the experiments with extended_cut = true')
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--stage', choices=['warmup', 'sample', 'pp', 'full', 'ucj'])
    parser.add_argument('--replicates', help='Comma-separated declared replicate numbers')
    parser.add_argument('--only', help='Comma-separated group substrings or method names')
    parser.add_argument('-f', '--force', action='store_true', help='Regenerate UCJ, archiving previous outputs')
    args = parser.parse_args(argv)
    if bool(args.experiment) == args.all:
        parser.error('Give one experiment or --all')
    study = load_study(args.study)
    if args.regenerate_extended_cut and not args.all:
        parser.error('--regenerate-extended-cut goes with --all')
    experiments = ([e for e in study.experiments.values() if e.generate] if args.all
                   else [study.experiment(args.experiment)])
    if args.all and not args.regenerate_extended_cut:
        extended = [e.name for e in experiments if e.extended_cut]
        experiments = [e for e in experiments if not e.extended_cut]
        if extended:
            print(f'Skipping the {len(extended)} experiments of the extended cut: {", ".join(extended)}', file=sys.stderr)
    any_calls = False
    warmups = set()
    for exp in experiments:
        calls = plan(study, exp, replicates=[int(x) for x in args.replicates.split(',')] if args.replicates else None,
                     only=args.only.split(',') if args.only else None, processing_only=args.stage == 'pp')
        if args.stage:
            calls = [c for c in calls if c.stage == args.stage]
        unique = []
        for call in calls:
            if call.stage == 'warmup':
                key = (exp.cache_dir, call.cache_key)
                if key in warmups:
                    continue
                warmups.add(key)
            unique.append(call)
        if unique:
            any_calls = True
            execute(study, exp, unique, dry_run=args.dry_run, force=args.force)
    if not any_calls:
        parser.error('No matching calls (warmup may already be cached)')


if __name__ == '__main__':
    main()
