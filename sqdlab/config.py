"""A study TOML (``studies/*.toml``): its systems and their frames, its experiments (stored data or a knob grid to run), its analyses.

Every key and knob value is checked on load, so a typo fails instead of dropping a setting; the analysis sections stay as written.
"""
from __future__ import annotations

import re
import tomllib
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from itertools import product
from pathlib import Path
from types import MappingProxyType
from typing import Any, Literal
from zoneinfo import ZoneInfo

from .benchmark_curves import FROM_THE_REPORT, NAMES, UCJ_SQD
from .columns import LEGACY_COLUMNS, REFERENCE, RESERVED, RUN_COLUMNS, UCJ_COLUMNS
from .layout import REPO_ROOT, repo_relative
from en_csf_angle_options import en_csf_angle_option_errors

from .registry import KNOBS, METHODS, UCJ_KNOBS, Knob, KnobValues, SchemaError, applicable_knobs, in_round_stem

DEFAULT_EXCLUDE = ("_STALE_", "_pre_phasefix", "_cache_warmup", "ucsf_cache", "_archive")
DEFAULT_CHEM_ACC_HA = 1.6e-3
DEFAULT_TIMEZONE = "America/Toronto"
ANALYSIS_SECTIONS = ("benchmark", "ablation", "comparison", "power", "parity", "diagnostics", "rounds_decided_during_the_run")
# an ablation turns one knob on and off, a comparison sets variants of one; the figures subfolder of each
CONTRAST_FAMILY = {"ablation": "ablations", "comparison": "diagnostics"}
CONTRAST_SECTIONS = tuple(CONTRAST_FAMILY)


def contrast_name(section: str, spec: Mapping[str, Any]) -> str:
    """The file stem of a declaration's figures and table: ``ablation_<name>`` or ``comparison_<name>``."""
    return f"{section}_{spec['name']}"


def angle_suffix(angles: str) -> str:
    """``en-csf`` -> ``en_csf``: how an angle source enters the name of a per-angle declaration."""
    return angles.replace("-", "_")


def declared_angle_sources(experiments: Mapping[str, Experiment]) -> list[str]:
    """The pair-amplitude (angle) sources the generated experiments sweep, in declaration order."""
    return list(dict.fromkeys(a for exp in experiments.values() for a in exp.knobs.get("angles", ())))


def held_fixed_in(study: Study, spec: Mapping[str, Any]) -> Mapping[str, Any]:
    """``spec`` with each ``held_fixed`` setting that is not its factor or in its filter added to the filter and taken off its blocks."""
    fixed = {k: v for k, v in study.held_fixed.items() if k != spec["factor"] and k not in spec.get("filter", {})}
    if not fixed:
        return spec
    out = {**spec, "filter": {**spec.get("filter", {}), **{k: [v] for k, v in fixed.items()}},
           "blocks": [b for b in spec.get("blocks", []) if b not in fixed]}
    if out.get("interaction") in fixed:
        del out["interaction"]
    return out


def contrast_specs(study: Study, section: str) -> list[Mapping[str, Any]]:
    """The declarations of ``section``, held-fixed settings added, a ``by_angles`` one as one declaration per declared angle source."""
    out: list[Mapping[str, Any]] = []
    for spec in (held_fixed_in(study, spec) for spec in study.sections.get(section, [])):
        if not spec.get("by_angles"):
            out.append(spec)
            continue
        out += [{**{k: v for k, v in spec.items() if k != "by_angles"}, "name": f"{spec['name']}_{angle_suffix(angle)}",
                 "filter": {**spec.get("filter", {}), "angles": [angle]}}
                for angle in declared_angle_sources(study.experiments)]
    return out


POWER_FACTORS = ("scorer", "rounds", "angles")     # the crossed factors of the pilot power analysis
DEFAULT_JOBS: dict[str, dict[str, int]] = {"sampling": {"default": 10, "uniform": 5}, "processing": {"default": 4}, "ucj": {"default": 4}}
Driver = Literal["qsense", "ucj"]


class ConfigError(ValueError):
    """A study TOML that is malformed, inconsistent, or points at files that do not exist."""


def _frozen(mapping: Mapping[str, Any]) -> Mapping[str, Any]:
    """A read-only copy of ``mapping``."""
    return MappingProxyType(dict(mapping))


@dataclass(frozen=True)
class System:
    """A physical system: its electrons and its orbital frames, each one set of integrals in one or more FCIDUMPs."""
    name: str
    label: str
    nelec: tuple[int, int]
    spin: int
    frames: Mapping[str, tuple[str, ...]]   # frame -> repo-relative FCIDUMPs holding its integrals
    reference_energy: float | None          # external reference; None -> FCI over every file
    geometry: str                           # systems sharing a geometry but not an active space
    af_blocks: tuple[tuple[int, ...], tuple[int, ...]] | None = None

    def fcidump(self, frame: str) -> str:
        """The file new sweeps use for ``frame``."""
        return self.frames[frame][0]


@dataclass(frozen=True)
class Resources:
    """The machine share of a sweep; ``cores``/``max_concurrent`` None: all cores, one driver per method."""
    cores: int | None
    max_concurrent: int | None
    jobs: Mapping[str, Mapping[str, int]]      # stage -> method (or "default") -> driver --n-jobs target

    def jobs_for(self, stage: str, method: str) -> int:
        """The driver's --n-jobs of ``method`` at ``stage``."""
        table = self.jobs[stage]
        return table.get(method, table["default"])


@dataclass(frozen=True)
class Group:
    """One group subdirectory: a system and one value of every split knob."""
    name: str
    system: str
    knobs: KnobValues


@dataclass(frozen=True)
class Experiment:
    """One results directory: stored data (``generate = false``), or a knob grid ``sqdlab.sweep`` runs."""
    name: str
    path: str                               # repo-relative results directory
    label: str
    driver: Driver
    generate: bool
    tags: Mapping[str, Any]
    frame: str | None                       # None: legacy QSENSE data, frames come from the records
    systems: tuple[str, ...]
    methods: tuple[str, ...]
    replicates: tuple[int, ...]
    knobs: KnobValues                       # sampling knobs (UCJ: every knob); lists are swept
    method_knobs: Mapping[str, KnobValues]
    post: KnobValues | None                 # None -> one full-mode pass (sample + diagonalize)
    pp_label: str | None
    cache_dir: str | None
    seed_salt: str
    resources: Resources
    stage_outputs: bool
    groups: tuple[Group, ...] = ()
    export_subspace_ground_states: bool = False    # main.py --export_subspace_ground_states in the sweep's calls
    extended_cut: bool = False                     # True: not in the manuscript; whole-study runs skip it unless asked

    def cell_knobs(self, group: Group, method: str) -> KnobValues:
        """Knob values of one (group, method) driver call: method settings over the experiment's, then the group's, then ``post``."""
        return {**self.knobs, **self.method_knobs.get(method, {}), **group.knobs, **(self.post or {})}


@dataclass(frozen=True)
class Study:
    """A loaded study TOML."""
    name: str
    label: str
    source: Path
    chem_acc_ha: float
    min_shots: int
    timezone: ZoneInfo
    output_dir: Path
    sweep_root: str | None
    exclude_dirs: tuple[str, ...]
    systems: Mapping[str, System]
    experiments: Mapping[str, Experiment]
    labels: Mapping[str, str]
    sections: Mapping[str, Any]
    fixed_conditions: tuple[str, ...] = ()     # lines of the box every figure carries: what the data cannot tell
    fixed_conditions_in_caption: bool = False     # the box's lines go to each figure's caption instead
    held_fixed: Mapping[str, Any] = field(default_factory=dict)     # knob -> the value every figure holds it at unless the figure varies it

    def frame_index(self) -> dict[str, tuple[str, str]]:
        """Repo-relative FCIDUMP path -> (system, frame)."""
        return {path: (system.name, frame)
                for system in self.systems.values() for frame, paths in system.frames.items() for path in paths}

    def experiment(self, query: str) -> Experiment:
        """The experiment named ``query``, or the only one whose name contains it."""
        if query in self.experiments:
            return self.experiments[query]
        hits = [name for name in self.experiments if query in name]
        if len(hits) != 1:
            raise ConfigError(f"{query!r} matches {len(hits)} experiments{': ' + ', '.join(hits) if hits else ''}")
        return self.experiments[hits[0]]


def _check_keys(table: Mapping[str, Any], where: str, required: tuple[str, ...],
                optional: tuple[str, ...] = ()) -> dict[str, Any]:
    """A copy of ``table``, which must hold every ``required`` key and no key outside ``required`` and ``optional``."""
    missing = [k for k in required if k not in table]
    unknown = sorted(set(table) - set(required) - set(optional))
    if missing:
        raise ConfigError(f"{where}: missing key(s) {missing}")
    if unknown:
        raise ConfigError(f"{where}: unknown key(s) {unknown}; allowed {sorted(required + optional)}")
    return dict(table)


def _existing(path: str, where: str) -> str:
    """The repo-relative form of ``path``, which must exist."""
    rel = repo_relative(path)
    if not (REPO_ROOT / rel).exists():
        raise ConfigError(f"{where}: path {rel!r} does not exist")
    return rel


_EN_CSF_ANGLE_OPTION_KNOBS = ("en_csf_angle_reference", "en_csf_angle_cap_magnitude")


_EN_CSF_ANGLE_RULE_KNOBS = ("angles", "avo", "enforce_spin_symmetry", "sector_admission_scorer", *_EN_CSF_ANGLE_OPTION_KNOBS)


def _en_csf_angle_option_errors(experiment: Experiment) -> list[str]:
    """The declared angle-option values that run in no driver call of ``experiment``, with why; the driver drops other invalid ones."""
    defaults = {"angles": ("mp2",), "avo": (False,), "enforce_spin_symmetry": (False,), "sector_admission_scorer": (None,),
                **{name: (KNOBS[name].read({}),) for name in _EN_CSF_ANGLE_OPTION_KNOBS}}
    usable = {(name, value): False for name in _EN_CSF_ANGLE_OPTION_KNOBS for value in experiment.knobs.get(name, ())}
    errors_of_value: dict[tuple[str, Any], set[str]] = {key: set() for key in usable}
    for group in experiment.groups:
        for method in experiment.methods:
            cell = applicable_knobs(experiment.cell_knobs(group, method), method)
            for values in product(*(cell.get(name) or defaults[name] for name in _EN_CSF_ANGLE_RULE_KNOBS)):
                combination = dict(zip(_EN_CSF_ANGLE_RULE_KNOBS, values))
                errors = en_csf_angle_option_errors(
                    reference=combination["en_csf_angle_reference"],
                    pair_amplitude_source=combination["angles"], avo=bool(combination["avo"]), no_pairs=False,
                    adaptive_sampling=METHODS[method].adaptive,
                    enforce_spin_symmetry=bool(combination["enforce_spin_symmetry"]),
                    sector_admission_scorer=combination["sector_admission_scorer"],
                    cap_magnitude=combination["en_csf_angle_cap_magnitude"])
                for name in _EN_CSF_ANGLE_OPTION_KNOBS:
                    key = (name, combination[name])
                    if key in usable:
                        if errors:
                            errors_of_value[key].update(f"group {group.name!r}, method {method!r}: {e}" for e in errors)
                        else:
                            usable[key] = True
    return [f"{name} = {value!r} runs in no group and method: " + "; ".join(sorted(errors_of_value[(name, value)]))
            for (name, value), ok in usable.items() if not ok]


def _knob_values(table: Mapping[str, Any], where: str, knobs: Mapping[str, Knob] = KNOBS) -> KnobValues:
    """The checked canonical values of a declared knob table, a single value as a one-element tuple."""
    out = {}
    for name, value in table.items():
        if name not in knobs:
            raise ConfigError(f"{where}: unknown knob {name!r}; known {sorted(knobs)}")
        values = value if isinstance(value, list) else [value]
        if name in _EN_CSF_ANGLE_OPTION_KNOBS and knobs is KNOBS:
            # records may hold legacy values; a declaration must name a current one, a legacy one ran under an older cap rule
            not_current = [v for v in values if v not in knobs[name].choices]
            if not_current:
                raise ConfigError(f"{where}.{name}: {not_current} not among the current values "
                                  f"{sorted(knobs[name].choices)} (en_csf_angle_options.py)")
        if name == "orbene_file":
            values = [_existing(v, f"{where}.{name}") for v in values]
        try:
            knob = knobs[name]
            # a list of a single-valued knob is split into one group per value (_split_knobs)
            out[name] = tuple(knob.check(values) if knob.listable or not values
                              else [knob.check([v])[0] for v in values])
        except SchemaError as exc:
            raise ConfigError(f"{where}.{name}: {exc}") from exc
    return _frozen(out)


def _parse_system(name: str, raw: Mapping[str, Any]) -> System:
    """The system ``[systems.<name>]`` declares; its FCIDUMPs must exist."""
    declared = _check_keys(raw, f"systems.{name}", ("label", "nelec", "frames"),
                           ("spin", "reference_energy", "af_blocks", "geometry"))
    if len(declared["nelec"]) != 2:
        raise ConfigError(f"systems.{name}.nelec must be [n_alpha, n_beta]")
    frames = {}
    for frame, paths in declared["frames"].items():
        paths = [paths] if isinstance(paths, str) else list(paths)
        if not paths:
            raise ConfigError(f"systems.{name}.frames.{frame} lists no FCIDUMP")
        frames[frame] = tuple(_existing(path, f"systems.{name}.frames.{frame}") for path in paths)
    if not frames:
        raise ConfigError(f"systems.{name}.frames is empty")
    af_blocks = declared.get("af_blocks")
    if af_blocks is not None and len(af_blocks) != 2:
        raise ConfigError(f"systems.{name}.af_blocks must be two orbital lists")
    return System(name=name, label=declared["label"], nelec=(int(declared["nelec"][0]), int(declared["nelec"][1])),
                  spin=int(declared.get("spin", 0)), frames=_frozen(frames), reference_energy=declared.get("reference_energy"),
                  geometry=str(declared.get("geometry", name)),
                  af_blocks=None if af_blocks is None else (tuple(map(int, af_blocks[0])), tuple(map(int, af_blocks[1]))))


def _parse_resources(raw: Mapping[str, Any], where: str) -> Resources:
    """The declared resources, job counts over ``DEFAULT_JOBS``."""
    declared = _check_keys(raw, where, (), ("cores", "max_concurrent", "jobs"))
    jobs = {stage: dict(table) for stage, table in DEFAULT_JOBS.items()}
    for stage, table in declared.get("jobs", {}).items():
        if stage not in jobs:
            raise ConfigError(f"{where}.jobs: unknown stage {stage!r}; use {sorted(jobs)}")
        bad = sorted(set(table) - set(METHODS) - {"default"})
        if bad:
            raise ConfigError(f"{where}.jobs.{stage}: unknown method(s) {bad}")
        if any(int(v) < 1 for v in table.values()):
            raise ConfigError(f"{where}.jobs.{stage}: job counts must be >= 1")
        jobs[stage].update({k: int(v) for k, v in table.items()})
    for key in ("cores", "max_concurrent"):
        if key in declared and int(declared[key]) < 1:
            raise ConfigError(f"{where}.{key} must be >= 1 (omit it for the default)")
    return Resources(declared.get("cores"), declared.get("max_concurrent"),
                     _frozen({stage: _frozen(table) for stage, table in jobs.items()}))


def _parse_replicates(value: Any, where: str) -> tuple[int, ...]:
    """The replicate numbers of a count (``1..n``) or of a list of distinct positive numbers."""
    replicates = tuple(range(1, int(value) + 1)) if isinstance(value, int) else tuple(int(r) for r in value)
    if not replicates or min(replicates) < 1 or len(set(replicates)) != len(replicates):
        raise ConfigError(f"{where} must be a positive count or a list of distinct positive ints")
    return replicates


def _check_stage_placement(where: str, layers: list[tuple[str, KnobValues]]) -> None:
    """With a ``post`` section, processing knobs live only there and sampling knobs never do."""
    for label, layer in layers:
        wrong = sorted(k for k in layer if (KNOBS[k].stage == "processing") != (label == "post"))
        if wrong:
            raise ConfigError(f"{where}.{label}: knob(s) {wrong} belong in "
                              f"{'the sampling knobs' if label == 'post' else where + '.post'}")


def _split_knobs(knobs: KnobValues, methods: tuple[str, ...]) -> list[str]:
    """Knobs with several values that one driver call cannot sweep, so each value gets its own group."""
    return [name for name, values in knobs.items() if len(values) > 1 and (
        not KNOBS[name].listable
        or (KNOBS[name].stage == "sampling" and not all(in_round_stem(KNOBS[name], m) for m in methods)))]


def _groups(systems: tuple[str, ...], knobs: KnobValues, split: list[str], knob_table: Mapping[str, Knob]
            ) -> tuple[Group, ...]:
    """One group per system and combination of the split knobs' values, named by their tokens."""
    order = [name for name in knob_table if name in split]
    groups = []
    for system in systems:
        for values in product(*(knobs[name] for name in order)):
            tokens = [knob_table[name].name_token(v) for name, v in zip(order, values)]
            groups.append(Group("_".join([system, *tokens]), system,
                                _frozen({name: (v,) for name, v in zip(order, values)})))
    names = [group.name for group in groups]
    if len(names) != len(set(names)):
        raise ConfigError('Sweep groups have duplicate directory names; use distinct input basenames or separate experiments with suffixes')
    return tuple(groups)


def experiment_name(study: str, systems: tuple[str, ...], frame: str, driver: Driver, fixed: KnobValues,
                    suffix: str | None, knob_table: Mapping[str, Knob], name_knobs: tuple[str, ...] | None = None,
                    split: KnobValues | None = None) -> str:
    """``<study>[_<system>+...]_<frame>[_ucj]_<fixed knob tokens in registry order>[_<suffix>]``.

    With ``name_knobs`` only those knobs are named, and no systems; a named knob that splits groups names all its values (``sen6-8+8``).
    """
    parts = [study]
    if systems != (study,) and name_knobs is None:
        parts.append("+".join(systems))
    parts.append(frame)
    if driver == "ucj":
        parts.append("ucj")
    for name, knob in knob_table.items():
        if name_knobs is not None and name not in name_knobs:
            continue
        if name in fixed:
            parts.append(knob.name_token(fixed[name][0]))
        elif name_knobs is not None and split and name in split:
            first, *rest = (knob.name_token(v) for v in split[name])
            prefix = knob.token or knob.name.replace("_", "")
            parts.append("+".join([first, *(token[len(prefix):].lstrip("-") for token in rest)]))
    if suffix:
        parts.append(suffix)
    return "_".join(parts)


_LEGACY_KEYS = ("dir", "generate", "label", "tags", "driver", "frame", "systems")
_GENERATED_KEYS = ("label", "tags", "driver", "frame", "system", "systems", "methods", "replicates", "knobs",
                   "method_knobs", "post", "pp_label", "cache_dir", "seed_salt", "resources", "stage_outputs",
                   "export_subspace_ground_states", "suffix", "generate", "dir", "extended_cut")


def _parse_tags(raw: Mapping[str, Any], where: str) -> Mapping[str, Any]:
    """An experiment's tags, which may not shadow a run-table column."""
    tags = dict(raw)
    clash = sorted(set(tags) & RESERVED)
    if clash:
        raise ConfigError(f"{where}.tags shadow run-table columns {clash}")
    return _frozen(tags)


def _parse_legacy(raw: Mapping[str, Any], where: str, systems: Mapping[str, System],
                  resources: Resources) -> Experiment:
    """An experiment of stored data, named by its directory."""
    entry = _check_keys(raw, where, ("dir", "generate"), _LEGACY_KEYS)
    if entry["generate"] is not False:
        raise ConfigError(f"{where}: an entry with `dir` is existing data; set generate = false")
    driver = entry.get("driver", "qsense")
    frame = entry.get("frame")
    if driver == "ucj" and frame is None:
        raise ConfigError(f"{where}: UCJ CSVs record no FCIDUMP path, so declare the `frame` they ran in")
    if frame is not None and not any(frame in system.frames for system in systems.values()):
        raise ConfigError(f"{where}.frame {frame!r} is not a frame of any system")
    path = _existing(entry["dir"], f"{where}.dir")
    name = Path(path).name
    names = tuple(entry.get("systems", systems))
    if set(names) - set(systems):
        raise ConfigError(f"{where}: unknown systems {set(names) - set(systems)}")
    return Experiment(name=name, path=path, label=entry.get("label", name), driver=driver, generate=False,
                      tags=_parse_tags(entry.get("tags", {}), where), frame=frame, systems=names, methods=(),
                      replicates=(), knobs=_frozen({}), method_knobs=_frozen({}), post=None, pp_label=None,
                      cache_dir=None, seed_salt="", resources=resources, stage_outputs=False)


def _parse_generated(raw: Mapping[str, Any], where: str, study: Mapping[str, Any], systems: Mapping[str, System]
                     ) -> Experiment:
    """An experiment of a knob grid, named by its fixed knobs; lists one driver call cannot sweep split it into groups.

    ``dir`` (with ``generate = true``) pins its folder and name: a study regenerates runs an earlier study stored.
    """
    required = ("frame", "replicates", "knobs") + (("methods",) if raw.get("driver", "qsense") == "qsense" else ())
    entry = _check_keys(raw, where, required, _GENERATED_KEYS)
    if entry.get("generate", True) is not True:
        raise ConfigError(f"{where}: generate = false needs the `dir` of the existing data")
    if study.get("sweep_root") is None and "dir" not in entry:
        raise ConfigError(f"{where}: set study.sweep_root, the directory generated experiments go in")
    driver: Driver = entry.get("driver", "qsense")
    if driver not in ("qsense", "ucj"):
        raise ConfigError(f"{where}.driver must be 'qsense' or 'ucj'")
    if ("system" in entry) == ("systems" in entry):
        raise ConfigError(f"{where}: give exactly one of `system` or `systems`")
    names = (entry["system"],) if "system" in entry else tuple(entry["systems"])
    for system in names:
        if system not in systems:
            raise ConfigError(f"{where}: system {system!r} is not declared")
        if entry["frame"] not in systems[system].frames:
            raise ConfigError(f"{where}: system {system!r} has no frame {entry['frame']!r}")
    replicates = _parse_replicates(entry["replicates"], f"{where}.replicates")
    resources = _parse_resources(entry.get("resources", {}), f"{where}.resources")
    salt = str(entry.get("seed_salt", study["name"]))
    common = dict(label=entry.get("label"), driver=driver, generate=True, tags=_parse_tags(entry.get("tags", {}), where),
                  frame=entry["frame"], systems=names, replicates=replicates, seed_salt=salt, resources=resources,
                  stage_outputs=bool(entry.get("stage_outputs", study.get("stage_outputs", False))),
                  extended_cut=bool(entry.get("extended_cut", False)),
                  export_subspace_ground_states=bool(entry.get("export_subspace_ground_states",
                                                               study.get("export_subspace_ground_states", False))))
    if driver == "ucj":
        extra = sorted({"methods", "method_knobs", "post", "pp_label", "cache_dir"} & set(entry))
        if extra:
            raise ConfigError(f"{where}: UCJ experiments take no {extra}")
        knobs = _knob_values(entry["knobs"], f"{where}.knobs", UCJ_KNOBS)
        post, methods, method_knobs, groups = None, (), {}, _groups(names, knobs, [], UCJ_KNOBS)
        fixed = {k: v for k, v in knobs.items() if len(v) == 1}
        name = experiment_name(study["name"], names, entry["frame"], driver, fixed, entry.get("suffix"), UCJ_KNOBS)
        cache_dir = None
    else:
        methods = tuple(entry["methods"])
        if len(methods) != len(set(methods)):
            raise ConfigError(f'{where}.methods contains duplicates')
        unknown = sorted(set(methods) - set(METHODS))
        if unknown or not methods:
            raise ConfigError(f"{where}.methods: unknown or empty {unknown}; known {sorted(METHODS)}")
        knobs = _knob_values(entry["knobs"], f"{where}.knobs")
        method_knobs = {m: _knob_values(v, f"{where}.method_knobs.{m}") for m, v in entry.get("method_knobs", {}).items()}
        if set(method_knobs) - set(methods):
            raise ConfigError(f"{where}.method_knobs names methods outside {where}.methods")
        post = _knob_values(entry["post"], f"{where}.post") if "post" in entry else None
        if common["export_subspace_ground_states"] and post is None:
            raise ConfigError(f"{where}: export_subspace_ground_states needs a post section: main.py exports the rounds' psi_0 "
                              "in the sample call and the final state in the post-processing call, not in one full call")
        if post is not None:
            _check_stage_placement(where, [("knobs", knobs), *((f"method_knobs.{m}", v) for m, v in
                                                              method_knobs.items()), ("post", post)])
        for label, layer, layer_methods in [*((f"method_knobs.{m}", v, (m,)) for m, v in method_knobs.items()),
                                            ("post", post or {}, methods)]:
            bad = _split_knobs(layer, layer_methods)
            if bad:
                raise ConfigError(f"{where}.{label}: {bad} cannot take several values there (one driver call "
                                  "cannot sweep them); list them in the experiment's knobs instead")
        split = _split_knobs(knobs, methods)
        groups = _groups(names, knobs, split, KNOBS)
        fixed = {k: v for k, v in {**knobs, **(post or {})}.items() if len(v) == 1}
        name = experiment_name(study["name"], names, entry["frame"], driver, fixed, entry.get("suffix"), KNOBS,
                               tuple(study["name_knobs"]) if "name_knobs" in study else None, {k: knobs[k] for k in split})
        if not entry.get("cache_dir"):
            raise ConfigError(f"{where}: set cache_dir (the UCSF cache the warm-up stage fills)")
        cache_dir = repo_relative(entry["cache_dir"])
    if "dir" in entry:
        path = repo_relative(entry["dir"])
        name = Path(path).name
    else:
        path = f"{repo_relative(study['sweep_root'])}/{name}"
    experiment = Experiment(name=name, path=path, methods=methods, knobs=knobs, method_knobs=_frozen(method_knobs),
                            post=post, pp_label=entry.get("pp_label"), cache_dir=cache_dir, groups=groups,
                            **{**common, "label": common["label"] or name})
    if driver == "qsense":
        errors = _en_csf_angle_option_errors(experiment)
        if errors:
            raise ConfigError(f"{where}: invalid en-csf angle options: " + "; ".join(errors))
    return experiment


def seed_reference_pairing_errors_of_the_study(experiments: Iterable[Experiment]) -> list[str]:
    """A seed determinant and its name go together, and within a study one name names one determinant: the round files and
    the warm-up folders carry the name only, the cache keys the determinant only."""
    errors, name_of, determinant_of = [], {}, {}
    for experiment in experiments:
        if experiment.driver != "qsense" or not experiment.generate:
            continue
        for group in experiment.groups:
            for method in experiment.methods:
                cell = experiment.cell_knobs(group, method)
                determinants, names = cell.get("seed_reference_determinant", ()), cell.get("seed_reference_name", ())
                where = f"{experiment.name}, group {group.name!r}, method {method!r}"
                if bool(determinants) != bool(names):
                    errors.append(f"{where}: seed_reference_determinant and seed_reference_name go together")
                for determinant, name in zip(determinants, names):
                    if name_of.setdefault(determinant, name) != name:
                        errors.append(f"{where}: the determinant {determinant} has two names, {name_of[determinant]} and {name}")
                    if determinant_of.setdefault(name, determinant) != determinant:
                        errors.append(f"{where}: the name {name} names two determinants, {determinant_of[name]} and {determinant}")
    return sorted(set(errors))


# columns an analysis section can filter or model on: the run table with its errors and the columns analysis.prepare adds, the UCJ table
_RUN_COLUMNS = frozenset((*RUN_COLUMNS, *REFERENCE, *LEGACY_COLUMNS, "S2_headline", "scorer", "uniform_budget_share", "round1_share",
                          "round1_budget_share", "sector_selection", "angle_reference", "angle_donor_source", "angle_method"))
_UCJ_COLUMNS = frozenset((*UCJ_COLUMNS, *REFERENCE, "S2_headline"))


def _check_columns(names: Iterable[str], allowed: frozenset[str], where: str) -> None:
    """Raise ConfigError unless every name is an ``allowed`` column."""
    unknown = sorted(set(names) - allowed)
    if unknown:
        raise ConfigError(f"{where}: unknown column(s) {unknown}")


EXACT_PT_VARIANTS = (False, True, "both")      # exact PT without amplitude access, with it, or both
_BENCHMARK_KEYS = ("label", "qsense", "ucj", "hci", "figures", "variants", "exact_pt_amplitude_access", "fixed_sectors",
                   "flat_draws_within_each_state", "uniform_shots_over_active_states", "uniform_senset", "headline_caption_note",
                   "benchmark_curves", "benchmark_curves_drawn", "benchmark_curves_smallest_shots")
# the curves the headline figures draw beside the headline, and the experiment each needs
_CURVES_BESIDE_THE_HEADLINE = (("fixed_sectors", "the experiment that funds every sector of its seniority set from round 1"),
                               ("flat_draws_within_each_state", "the experiment run with flat draws within each state"),
                               ("uniform_shots_over_active_states", "the experiment whose uniform_sectors runs it draws"))
_CONTRAST_KEYS = ("filter", "match", "blocks", "interaction", "defined_by", "bars", "description", "dimension", "by_angles",
                  "curves_by", "folder")
_DIAGNOSTICS_FLAGS = ("baseline_state_analyses", "preparation_state_analyses", "statistical_and_sampling_figures",
                      "subspace_state_analyses")
_ROUNDS_DECIDED_DURING_THE_RUN_KEYS = ("figure", "arms", "decision", "factor", "design", "trajectory", "surface", "error_bound_lines",
                                       "allocation_scorers_drawn", "benchmark_curves", "every_setting_table", "configurations_figures",
                                       "benchmark_curves_drawn", "setting_diagnostics", "benchmark_curves_smallest_shots",
                                       "benchmark_after_every_round", "policies_after_every_round")
# the factor columns a surface figure draws over: b, epsilon_1 and epsilon_2
_SURFACE_COLUMNS = ("shots_per_round_policy_fixed_shots", "rounds_policy_energy_lowering_threshold", "sector_admission_threshold")


def _check_true_or_false(table: Mapping[str, Any], key: str, where: str) -> None:
    """Raise ConfigError unless ``table[key]``, when given, is true or false."""
    if not isinstance(table.get(key, False), bool):
        raise ConfigError(f"{where}.{key} must be true or false")


def _check_figure_name(name: Any, where: str) -> None:
    """Raise ConfigError unless ``name`` can name figure files."""
    if not re.fullmatch(r"[a-z0-9_]+", str(name)):
        raise ConfigError(f"{where}.name must be lowercase letters, digits and underscores (it names the figure files)")


def _check_declared_experiments(listed: Any, conditions: set[str] | None, where: str) -> None:
    """Raise ConfigError unless ``listed`` names declared experiments, at least one."""
    unknown = sorted(set(listed) - (conditions or set()))
    if not listed or unknown:
        raise ConfigError(f"{where}.experiments: unknown or empty {unknown}; they name declared experiments")


def _declared_and_extension_levels(factor: Mapping[str, Any]) -> list[Any]:
    """A declared factor's levels, then its extension levels."""
    return [*factor["levels"], *factor.get("extension_levels", [])]


# [benchmark.figures] switches of figures a study may leave out, each drawn unless set false (owner, 2026-12-10: "I don't really use them")
FIGURES_A_STUDY_MAY_LEAVE_OUT = ("inset_variants", "one_hyperparameter_at_a_time", "lowest_scored_policy_score_floor")


def _check_benchmark_figures(raw: Mapping[str, Any], tags: set[str]) -> None:
    """Check ``[benchmark.figures]``."""
    figures = _check_keys(raw, "benchmark.figures", (), ("by_angles", "by_scorer", "filter", "drop_replicate_points", "font_scale", "spin_tags", "hyperparameter_twin_axes", "caption_legends",
                                                       "dimension_hci_legend_lower_left_others_upper_right", *FIGURES_A_STUDY_MAY_LEAVE_OUT))
    # owner, 2026-12-11: the benchmark figures versus dimension with two legends, HCI at lower left and every other curve at upper right
    two_legends = figures.get("dimension_hci_legend_lower_left_others_upper_right", False)
    if not isinstance(two_legends, bool):
        raise ConfigError("benchmark.figures.dimension_hci_legend_lower_left_others_upper_right must be true or false")
    if two_legends and "dimension_columns" in figures.get("caption_legends", {}):
        raise ConfigError("benchmark.figures.dimension_hci_legend_lower_left_others_upper_right replaces caption_legends.dimension_columns: set one")
    # dimension_enlarge, dimension_reference_label_scale: the enlarge search and larger reference-line names, versus dimension only
    legends = _check_keys(figures.get("caption_legends", {}), "benchmark.figures.caption_legends", (),
                          ("enlarge", "dimension_columns", "ablation_of_the_method_larger_text", "dimension_enlarge", "dimension_reference_label_scale",
                           "dimension_hci_seed_named_by_its_shell", "ablation_of_the_method_text_scale", "ablation_of_the_method_arm_names",
                           "benchmark_text_scale", "stopping_points_dimension_chemical_accuracy_below", "shots_legend_share_of_the_axis_labels"))
    # benchmark_text_scale: per view (dimension, shots), the caption benchmark figures' axis titles, panel titles and reference names
    views = legends.get("benchmark_text_scale", {})
    if not isinstance(views, Mapping) or set(views) - {"dimension", "shots"} or any(
            isinstance(v, bool) or not isinstance(v, (int, float)) or not 0 < v <= 3 for v in views.values()):
        raise ConfigError("benchmark.figures.caption_legends.benchmark_text_scale: a table of dimension and/or shots, each a number in (0, 3]")
    # ablation_of_the_method_arm_names: the arms as the manuscript names them (figure_legends.ABLATION_ARM_NAMES)
    # dimension_hci_seed_named_by_its_shell: HCI without its thresholds, its seed named closed or open shell (figure_legends.hci_seed_named_by_its_shell)
    booleans = ("enlarge", "ablation_of_the_method_larger_text", "dimension_enlarge", "dimension_hci_seed_named_by_its_shell", "ablation_of_the_method_arm_names")
    if not all(isinstance(legends.get(key, False), bool) for key in booleans):
        raise ConfigError("benchmark.figures.caption_legends." + ", ".join(booleans) + " must be true or false")
    # ablation_of_the_method_text_scale: every text of the larger-text ablation figures, ticks included, times this; 1 by default
    # stopping_points_dimension_chemical_accuracy_below: the name of the chemical-accuracy line below its line in the caption stopping-point figures versus dimension
    if not isinstance(legends.get("stopping_points_dimension_chemical_accuracy_below", False), bool):
        raise ConfigError("benchmark.figures.caption_legends.stopping_points_dimension_chemical_accuracy_below must be true or false")
    # shots_legend_share_of_the_axis_labels: the share of the smallest axis label the legend of a caption benchmark figure versus shots may take (.9 by default)
    for key in ("dimension_reference_label_scale", "ablation_of_the_method_text_scale", "shots_legend_share_of_the_axis_labels"):
        scale = legends.get(key, 1.0)
        if isinstance(scale, bool) or not isinstance(scale, (int, float)) or not 0 < scale <= 3:
            raise ConfigError(f"benchmark.figures.caption_legends.{key} must be a number in (0, 3]")
    label_scale = legends.get("dimension_reference_label_scale", 1.0)
    if isinstance(label_scale, bool) or not isinstance(label_scale, (int, float)) or not 0 < label_scale <= 3:
        raise ConfigError("benchmark.figures.caption_legends.dimension_reference_label_scale must be a number in (0, 3]")
    if "dimension_columns" in legends and (not isinstance(legends["dimension_columns"], list) or not legends["dimension_columns"]
            or any(type(n) is not int or n < 1 for n in legends["dimension_columns"])):
        raise ConfigError("benchmark.figures.caption_legends.dimension_columns must be a list of positive integers")
    if not all(isinstance(figures.get(key, True), bool) for key in ("by_angles", "by_scorer", "drop_replicate_points", "spin_tags", "hyperparameter_twin_axes",
                                                                    *FIGURES_A_STUDY_MAY_LEAVE_OUT)):
        raise ConfigError("benchmark.figures.by_angles, by_scorer, drop_replicate_points, spin_tags, hyperparameter_twin_axes, "
                          + ", ".join(FIGURES_A_STUDY_MAY_LEAVE_OUT) + " must be true or false")
    scale = figures.get("font_scale", 1.15)
    if isinstance(scale, bool) or not isinstance(scale, (int, float)) or not 0 < scale <= 5:
        raise ConfigError("benchmark.figures.font_scale must be a number in (0, 5]: every text size of the figures, 1.15 by default")
    _check_columns(figures.get("filter", {}), _RUN_COLUMNS | tags, "benchmark.figures.filter")


def _check_benchmark_variants(raw: Mapping[str, Any], tags: set[str]) -> None:
    """Check ``[benchmark.variants]``."""
    variants = _check_keys(raw, "benchmark.variants", (), ("knobs_held_at_headline", "excluded_values"))
    if not isinstance(variants.get("knobs_held_at_headline", []), list) or not isinstance(variants.get("excluded_values", {}), dict):
        raise ConfigError("benchmark.variants: knobs_held_at_headline is a list of run columns, excluded_values a table of run column -> values")
    _check_columns(variants.get("knobs_held_at_headline", []), _RUN_COLUMNS | tags, "benchmark.variants.knobs_held_at_headline")
    _check_columns(variants.get("excluded_values", {}), _RUN_COLUMNS | tags, "benchmark.variants.excluded_values")


def _check_curves_beside_the_headline(benchmark: Mapping[str, Any], conditions: set[str] | None) -> None:
    """Check the declared curves beside the headline: each names declared experiments and sets no amplitude access."""
    for curve, needs in _CURVES_BESIDE_THE_HEADLINE:
        if curve not in benchmark:
            continue
        selection = benchmark[curve]
        if "experiment" not in selection:
            raise ConfigError(f"benchmark.{curve} needs `experiment`: {needs}")
        if "amp_access" in selection:
            raise ConfigError(f"benchmark.{curve}.amp_access is set by benchmark.exact_pt_amplitude_access; declare it there")
        _check_columns(selection, _RUN_COLUMNS | {"experiment"}, f"benchmark.{curve}")
        named = [selection["experiment"]] if isinstance(selection["experiment"], str) else list(selection["experiment"])
        unknown = [] if conditions is None else sorted(set(named) - conditions)
        if unknown:
            raise ConfigError(f"benchmark.{curve}.experiment names no declared experiment: {unknown}")


def _check_benchmark_ucj(benchmark: Mapping[str, Any]) -> None:
    """Check ``[benchmark.ucj]`` and its ``curve`` table."""
    _check_columns(benchmark.get("ucj", {}), _UCJ_COLUMNS | {"include_legacy", "rotated", "curve", "every_frame_in_figures"}, "benchmark.ucj")
    if not isinstance(benchmark.get("ucj", {}).get("curve", {}), dict):
        raise ConfigError("benchmark.ucj.curve must be a table of UCJ columns (e.g. reps, split_spins) that fix the configuration of the "
                          "benchmark curve")
    _check_columns(benchmark.get("ucj", {}).get("curve", {}), _UCJ_COLUMNS, "benchmark.ucj.curve")
    if "pp_rot" in benchmark.get("ucj", {}) and not benchmark["ucj"].get("rotated", False):
        raise ConfigError("benchmark.ucj.pp_rot selects a rotation, so it needs benchmark.ucj.rotated = true (UCJ is otherwise unrotated)")
    for key in ("rotated", "include_legacy", "every_frame_in_figures"):
        _check_true_or_false(benchmark.get("ucj", {}), key, "benchmark.ucj")


def _check_benchmark_hci(raw: Mapping[str, Any], frames: set[str]) -> None:
    """Check ``[benchmark.hci]``: its thresholds, frames and seeds."""
    hci = _check_keys(raw, "benchmark.hci", ("frames", "eps"), ("seeds", "af_valid_frames", "tol", "lines", "labelled_eps", "singlet",
                                                                  "spin_completion_every_iteration", "spin_completion_every_iteration_seeds", "spin_table"))
    if not isinstance(hci.get("singlet", False), bool):
        raise ConfigError("benchmark.hci.singlet must be true or false (true: the grid also with the singlet enforced, drawn beside it)")
    if not isinstance(hci.get("spin_completion_every_iteration", False), bool):
        raise ConfigError("benchmark.hci.spin_completion_every_iteration must be true or false (true: the grid also with the determinant set spin completed "
                          "after every HCI iteration and the lowest root of any spin, drawn beside it)")
    eps = hci["eps"]
    lists = list(eps.values()) if isinstance(eps, dict) else [eps]
    if (isinstance(eps, dict) and set(eps) - {"hf", "af"}) or not all(
            isinstance(v, list) and v and all(isinstance(e, (int, float)) and not isinstance(e, bool) and e > 0 for e in v) for v in lists):
        raise ConfigError("benchmark.hci.eps: a list of positive thresholds, or a table of one such list per seed (hf, af)")
    if not isinstance(hci.get("lines", True), bool):
        raise ConfigError("benchmark.hci.lines must be true or false (false: markers only, no line through the HCI points)")
    labelled = hci.get("labelled_eps", [])      # accepted for the studies that set it; the figures no longer label points (thresholds in the legend)
    if not (isinstance(labelled, list) and all(isinstance(e, (int, float)) and e > 0 for e in labelled)):
        raise ConfigError("benchmark.hci.labelled_eps: the thresholds whose HCI points carry a label in the headline dimension figures")
    for key in ("frames", "af_valid_frames"):
        unknown = sorted(set(hci.get(key, ())) - frames)
        if unknown:
            raise ConfigError(f"benchmark.hci.{key}: {unknown} are not frames of any system")
    if set(hci.get("seeds", ("hf", "af"))) - {"hf", "af"}:
        raise ConfigError("benchmark.hci.seeds: use 'hf' and/or 'af'")
    # owner, 2026-12-11: the spin-completed grid for some seeds only ([2Fe-2S]: AF); every seed by default
    completed_seeds = hci.get("spin_completion_every_iteration_seeds", list(hci.get("seeds", ("hf", "af"))))
    if not (isinstance(completed_seeds, list) and completed_seeds and set(completed_seeds) <= set(hci.get("seeds", ("hf", "af")))):
        raise ConfigError("benchmark.hci.spin_completion_every_iteration_seeds: a non-empty list of seeds from benchmark.hci.seeds")


def _check_benchmark(raw: Mapping[str, Any], frames: set[str], tags: set[str], conditions: set[str] | None) -> None:
    """Check ``[benchmark]`` and its subtables."""
    benchmark = _check_keys(raw, "benchmark", (), _BENCHMARK_KEYS)
    if not isinstance(benchmark.get("uniform_senset", ""), str):
        raise ConfigError("benchmark.uniform_senset must be a seniority set such as \"0-2-4-6\": the uniform curve's, when it is not the "
                          "headline's")
    if not isinstance(benchmark.get("headline_caption_note", ""), str):
        raise ConfigError("benchmark.headline_caption_note must be a string: sentences the two headline figures' captions end with")
    variant = benchmark.get("exact_pt_amplitude_access", False)
    if not (isinstance(variant, bool) or variant == "both"):
        raise ConfigError(f"benchmark.exact_pt_amplitude_access must be one of {list(EXACT_PT_VARIANTS)} (false: exact PT without amplitude "
                          "access, true: with it, \"both\": both variants)")
    if "amp_access" in benchmark.get("qsense", {}):
        raise ConfigError("benchmark.qsense.amp_access is set by benchmark.exact_pt_amplitude_access; declare it there")
    if "figures" in benchmark:
        _check_benchmark_figures(benchmark["figures"], tags)
    if "variants" in benchmark:
        _check_benchmark_variants(benchmark["variants"], tags)
    _check_columns(benchmark.get("qsense", {}), _RUN_COLUMNS | {"experiment"}, "benchmark.qsense")
    _check_curves_beside_the_headline(benchmark, conditions)
    _check_benchmark_curves(benchmark, {"benchmark": benchmark}, "benchmark")     # a fixed-round study's benchmark against the baselines
    _check_benchmark_ucj(benchmark)
    if "hci" in benchmark:
        _check_benchmark_hci(benchmark["hci"], frames)


def _check_contrasts(top: Mapping[str, Any], tags: set[str], conditions: set[str] | None, angle_sources: list[str] | None) -> None:
    """Check every ``[[ablation]]`` and ``[[comparison]]``; their names, once expanded per angle source, are unique across both."""
    names: set[str] = set()
    for section in CONTRAST_SECTIONS:
        for i, raw in enumerate(top.get(section, [])):
            where = f"{section}[{i}]"
            contrast = _check_keys(raw, where, ("name", "factor", "reference", "levels"), _CONTRAST_KEYS)
            if not all(isinstance(contrast.get(key, False), bool) for key in ("by_angles", "dimension")):
                raise ConfigError(f"{where}: by_angles and dimension must be true or false")
            expanded = ([f"{contrast['name']}_{angle_suffix(angle)}" for angle in angle_sources or []] if contrast.get("by_angles")
                        else [contrast["name"]])
            if contrast.get("by_angles") and (not expanded or contrast["factor"] == "angles" or "angles" in contrast.get("filter", {})):
                raise ConfigError(f"{where}: by_angles needs at least one declared angle source, and neither the factor nor the filter may "
                                  "fix `angles`")
            if any(not re.fullmatch(r"[A-Za-z0-9._-]+", str(n)) or n in names for n in expanded):
                raise ConfigError(f"{where}.name {contrast['name']!r} must be unique (across {' and '.join(CONTRAST_SECTIONS)}, also once "
                                  "expanded per angle source) and file-name safe (letters, digits, . _ -)")
            names.update(expanded)
            wanted = contrast.get("filter", {}).get("condition", [])
            unknown = [] if conditions is None else sorted(set([wanted] if isinstance(wanted, str) else wanted) - conditions)
            if unknown:
                raise ConfigError(f"{where}.filter.condition names no declared experiment: {unknown}")
            _check_columns([contrast["factor"], *contrast.get("blocks", ()), *contrast.get("match", ()), *contrast.get("filter", {}),
                            *contrast.get("defined_by", ()), *([contrast["interaction"]] if "interaction" in contrast else [])],
                           _RUN_COLUMNS | tags, where)
            if contrast["factor"] in contrast.get("blocks", ()):
                raise ConfigError(f"{where}: the factor {contrast['factor']!r} cannot also be a block")
            if "curves_by" in contrast and contrast["curves_by"] not in contrast.get("blocks", ()):
                raise ConfigError(f"{where}: curves_by {contrast['curves_by']!r} must also be a block (each of its values is tested apart)")
            if "folder" in contrast and not re.fullmatch(r"[A-Za-z0-9_-]+", str(contrast["folder"])):
                raise ConfigError(f"{where}: folder must be one file-name safe word (e.g. tests)")
            if contrast["reference"] not in contrast["levels"] or len(contrast["levels"]) < 2:
                raise ConfigError(f"{where}: levels {contrast['levels']} must hold the reference {contrast['reference']!r} and another level")


def _check_parity(raw: Mapping[str, Any], where: str, tags: set[str]) -> None:
    """Check one ``[[parity]]``; its notebook must exist."""
    parity = _check_keys(raw, where, ("name", "notebook", "keys"), ("filter", "values", "note", "recode"))
    _existing(parity["notebook"], f"{where}.notebook")
    _check_columns(parity.get("filter", {}), _RUN_COLUMNS | tags, where + ".filter")
    _check_columns(parity["keys"].values(), _RUN_COLUMNS | {"mean_dim", "geom_mean", "n"}, where + ".keys")


def _check_diagnostics(raw: Mapping[str, Any]) -> None:
    """Check ``[diagnostics]``; its subspace-state roots must exist."""
    diagnostics = _check_keys(raw, "diagnostics", (), ("dmrg_bond_dims", "subspace_state_roots", *_DIAGNOSTICS_FLAGS))
    for flag in _DIAGNOSTICS_FLAGS:
        _check_true_or_false(diagnostics, flag, "diagnostics")
    roots = diagnostics.get("subspace_state_roots", [])
    if not isinstance(roots, list) or not all(isinstance(r, str) for r in roots):
        raise ConfigError("diagnostics.subspace_state_roots must be a list of repo-relative directories")
    for root in roots:
        _existing(root, "diagnostics.subspace_state_roots")
    dims = diagnostics.get("dmrg_bond_dims", [])
    if not isinstance(dims, list) or any(isinstance(v, bool) or not isinstance(v, int) or v < 2 for v in dims):
        raise ConfigError("diagnostics.dmrg_bond_dims must be a list of bond dimensions (integers >= 2)")


def _check_benchmark_curves(section: Mapping[str, Any], top: Mapping[str, Any], where: str) -> None:
    """Check the benchmark curves a section declares (``benchmark_curves``, ``_drawn``, ``_smallest_shots``); ``top`` holds [benchmark]."""
    # benchmark_curves: a baseline -> the report's UCJ-SQD curve or the path of a table of its runs, which need not exist yet
    curves = section.get("benchmark_curves", {})
    if not isinstance(curves, Mapping) or any(b not in NAMES or not isinstance(s, str) or not s for b, s in curves.items()):
        raise ConfigError(f"{where}.benchmark_curves: a baseline ({', '.join(NAMES)}) -> \"{FROM_THE_REPORT}\" or "
                          "the path of a table of baseline runs")
    if any(s == FROM_THE_REPORT and b != "ucj_sqd" for b, s in curves.items()):
        raise ConfigError(f"{where}.benchmark_curves: only ucj_sqd comes from \"{FROM_THE_REPORT}\"")
    if any(b in UCJ_SQD for b in curves) and not top.get("benchmark", {}).get("ucj", {}).get("curve", {}).get("reps"):
        raise ConfigError(f"{where}.benchmark_curves: a UCJ-SQD curve needs [benchmark.ucj.curve] reps, the repetitions it is drawn at")
    # benchmark_curves_drawn: the declared curves the figures draw; every one when absent
    drawn_curves = section.get("benchmark_curves_drawn", list(curves))
    if not isinstance(drawn_curves, list) or set(drawn_curves) - set(curves):
        raise ConfigError(f"{where}.benchmark_curves_drawn: a list of declared benchmark curves")
    # benchmark_curves_smallest_shots: a declared curve -> the smallest shot budget its figures and ratios keep
    smallest = section.get("benchmark_curves_smallest_shots", {})
    if not isinstance(smallest, Mapping) or set(smallest) - set(curves) or any(
            isinstance(v, bool) or not isinstance(v, (int, float)) or v <= 0 for v in smallest.values()):
        raise ConfigError(f"{where}.benchmark_curves_smallest_shots: a declared benchmark curve -> a positive shot count")


def _check_rounds_settings(section: Mapping[str, Any], top: Mapping[str, Any]) -> None:
    """Check the plain settings of ``[rounds_decided_during_the_run]``: its flags, benchmark curves and scorers drawn."""
    # error_bound_lines: the epsilon_2 figures draw each run's bound instead of sqrt(epsilon_2); off by default, it costs a computation
    _check_true_or_false(section, "error_bound_lines", "rounds_decided_during_the_run")
    _check_benchmark_curves(section, top, "rounds_decided_during_the_run")
    # every_setting_table: one table of every setting without a score floor; off when absent
    _check_true_or_false(section, "every_setting_table", "rounds_decided_during_the_run")
    # configurations_figures: one figure, or one per system with the epsilon_1 labels by their power of ten
    if section.get("configurations_figures", "one_figure") not in ("one_figure", "one_figure_per_system"):
        raise ConfigError("rounds_decided_during_the_run.configurations_figures must be \"one_figure\" or \"one_figure_per_system\"")
    # allocation_scorers_drawn: the scorers the figures draw, every one when absent; the tables keep every scorer
    drawn = section.get("allocation_scorers_drawn", [])
    if not isinstance(drawn, list) or not all(isinstance(s, str) for s in drawn):
        raise ConfigError("rounds_decided_during_the_run.allocation_scorers_drawn must be a list of scorer names (e.g. en_noamp)")


def _check_factors(factors: Iterable[Mapping[str, Any]]) -> set[str]:
    """Check every ``[[rounds_decided_during_the_run.factor]]``; returns their names."""
    factor_names: set[str] = set()
    for i, raw in enumerate(factors):
        where = f"rounds_decided_during_the_run.factor[{i}]"
        # square_root_unit: the unit of the level's square root, written beside it; extension_levels: levels only some runs have,
        # kept out of everything that reads the complete factorial
        factor = _check_keys(raw, where, ("name", "column", "label", "unit", "levels", "reference"),
                             ("values", "rank_by_least_work", "square_root_unit", "extension_levels", "symbol_names_the_square_root"))
        # symbol_names_the_square_root: the label's symbol names the level's square root, in square_root_unit (absent: true; false for the
        # older notation with the square root written out)
        if not isinstance(factor.get("symbol_names_the_square_root", False), bool) or (
                factor.get("symbol_names_the_square_root") and not factor.get("square_root_unit")):
            raise ConfigError(f"{where}.symbol_names_the_square_root must be true or false, and true only with square_root_unit")
        # the factor's name becomes a column of the run table beside the run columns
        if not re.fullmatch(r"[a-z0-9_]+", str(factor["name"])) or factor["name"] in _RUN_COLUMNS or factor["name"] in factor_names:
            raise ConfigError(f"{where}.name: lowercase letters, digits and underscores, unique, and no run column's name")
        _check_columns([factor["column"]], _RUN_COLUMNS, where)
        if not isinstance(factor["levels"], list) or len(factor["levels"]) < 1 or factor["reference"] not in factor["levels"]:
            raise ConfigError(f"{where}: at least one level (a factor run at one level so far), the reference among them")
        if len(factor.get("rank_by_least_work", factor["levels"])) != len(factor["levels"]):
            raise ConfigError(f"{where}.rank_by_least_work: one rank per level (0: the least work or new formalism, plan 3.5)")
        if "values" in factor and any(len(v) != len(factor["levels"]) for v in factor["values"].values()):
            raise ConfigError(f"{where}.values: one value per level for each allocation scorer")
        extension = factor.get("extension_levels", [])
        if not isinstance(extension, list) or (extension and "values" in factor) or any(
                isinstance(v, bool) or not isinstance(v, (int, float)) or v in factor["levels"] for v in extension):
            raise ConfigError(f"{where}.extension_levels: numbers that are not among the levels (not for a factor declared by `values`)")
        factor_names.add(factor["name"])
    return factor_names


def _check_designs(designs: Iterable[Mapping[str, Any]], factor_names: set[str], conditions: set[str] | None) -> None:
    """Check every ``[[rounds_decided_during_the_run.design]]``: a declared experiment and the declared factors that vary in it."""
    for i, raw in enumerate(designs):
        where = f"rounds_decided_during_the_run.design[{i}]"
        # extension_experiments: experiments whose every run is at an extension level of one of the design's factors
        # joined_experiments: further experiments whose runs belong to the design (the same factors, e.g. one run folder per scorer)
        design = _check_keys(raw, where, ("name", "experiment", "factors"), ("extension_experiments", "joined_experiments"))
        if design["experiment"] not in (conditions or set()) or not design["factors"] or set(design["factors"]) - factor_names:
            raise ConfigError(f"{where}: a declared experiment and the declared factors that vary in it "
                              f"(unknown: {sorted(set(design['factors']) - factor_names)})")
        extension = design.get("extension_experiments", [])
        if not isinstance(extension, list) or set(extension) - (conditions or set()) or design["experiment"] in extension:
            raise ConfigError(f"{where}.extension_experiments: declared experiments other than the design's own")
        joined = design.get("joined_experiments", [])
        if not isinstance(joined, list) or set(joined) - (conditions or set()) or design["experiment"] in joined:
            raise ConfigError(f"{where}.joined_experiments: declared experiments other than the design's own")


def _check_arms(arms: Mapping[str, Any], tags: set[str], conditions: set[str] | None) -> None:
    """Check ``[rounds_decided_during_the_run.arms]``: each a declared experiment and run-column values."""
    for name, arm in arms.items():
        where = f"rounds_decided_during_the_run.arms.{name}"
        if not isinstance(arm, Mapping) or arm.get("experiment") not in (conditions or set()):
            raise ConfigError(f"{where}: give the `experiment` (a declared experiment) and the run-column values of the arm")
        _check_columns([k for k in arm if k != "experiment"], _RUN_COLUMNS | tags, where)


def _check_decisions(decisions: Iterable[Mapping[str, Any]], factor_names: set[str], arms: Mapping[str, Any],
                     design_factors: Mapping[str, set[str]]) -> None:
    """Check every decision: of a factor's levels, of two designs' shot policies, or of series of arms."""
    for i, decision in enumerate(decisions):
        where = f"rounds_decided_during_the_run.decision[{i}]"
        if decision.get("kind") == "factor":
            # the levels of one factor in every design that varies it; split_by: factors within whose levels it is also read
            checked = _check_keys(decision, where, ("name", "title", "kind", "factor"), ("split_by",))
            if (not re.fullmatch(r"[a-z0-9_]+", str(checked["name"])) or checked["factor"] not in factor_names
                    or set(checked.get("split_by", [])) - factor_names):
                raise ConfigError(f"{where}: name in lowercase letters, digits and underscores; factor and split_by among the declared factors")
            continue
        if decision.get("kind") == "policy":
            # two designs of different shot policies; each_level_of: a factor of the second, compared level by level
            checked = _check_keys(decision, where, ("name", "title", "kind", "designs"), ("each_level_of", "rank_by_least_work"))
            pair = checked["designs"]
            if (not re.fullmatch(r"[a-z0-9_]+", str(checked["name"])) or not isinstance(pair, list) or len(pair) != 2
                    or set(pair) - set(design_factors) or len(checked.get("rank_by_least_work", [0, 0])) != 2
                    or ("each_level_of" in checked and checked["each_level_of"] not in design_factors.get(pair[-1], set()))):
                raise ConfigError(f"{where}: name in lowercase letters, digits and underscores; two declared designs, one rank each, and "
                                  "each_level_of a factor of the second")
            continue
        # same_samples: also read whether two arms of a series sampled the same determinants
        checked = _check_keys(decision, where, ("name", "title", "kind", "series"), ("levels", "same_samples"))
        if not re.fullmatch(r"[a-z0-9_]+", str(checked["name"])) or checked["kind"] not in ("paired", "trade_off"):
            raise ConfigError(f"{where}: name in lowercase letters, digits and underscores; kind 'paired', 'trade_off', 'factor' or 'policy'")
        for j, raw_series in enumerate(checked["series"]):
            series = _check_keys(raw_series, f"{where}.series[{j}]", ("label", "arms"), ())
            if not series["arms"] or set(series["arms"]) - set(arms):
                raise ConfigError(f"{where}.series[{j}].arms: unknown or empty {sorted(set(series['arms']) - set(arms))}")
            if checked["kind"] == "paired" and len(series["arms"]) != len(checked.get("levels", [])):
                raise ConfigError(f"{where}.series[{j}]: a paired decision gives one arm per level ({checked.get('levels', [])})")


def _check_figure_groups(groups: Iterable[Mapping[str, Any]], conditions: set[str] | None) -> None:
    """Check every ``[[rounds_decided_during_the_run.figure]]``: a name and declared experiments."""
    for i, raw in enumerate(groups):
        where = f"rounds_decided_during_the_run.figure[{i}]"
        group = _check_keys(raw, where, ("name", "title", "experiments"), ())
        _check_figure_name(group["name"], where)
        _check_declared_experiments(group["experiments"], conditions, where)


def _check_trajectories(trajectories: Iterable[Mapping[str, Any]], declared_factors: Mapping[str, Mapping[str, Any]],
                        conditions: set[str] | None) -> None:
    """Check every trajectory figure: each round's error against the shots so far."""
    for i, raw in enumerate(trajectories):
        # held: a level of each other factor; stops_marked: the epsilon_1 factor
        where = f"rounds_decided_during_the_run.trajectory[{i}]"
        trajectory = _check_keys(raw, where, ("name", "title", "experiments"), ("held", "stops_marked"))
        _check_figure_name(trajectory["name"], where)
        _check_declared_experiments(trajectory["experiments"], conditions, where)
        held = trajectory.get("held", {})
        if not isinstance(held, Mapping) or any(n not in declared_factors or v not in declared_factors[n]["levels"] for n, v in held.items()):
            raise ConfigError(f"{where}.held: each a declared factor and one of its levels")
        if "stops_marked" in trajectory and (trajectory["stops_marked"] not in declared_factors
                                             or declared_factors[trajectory["stops_marked"]]["column"]
                                             != "rounds_policy_energy_lowering_threshold"):
            raise ConfigError(f"{where}.stops_marked: the declared factor of epsilon_1 (rounds_policy_energy_lowering_threshold)")


def _check_surfaces(surfaces: Iterable[Mapping[str, Any]], designs_by_name: Mapping[str, Mapping[str, Any]],
                    declared_factors: Mapping[str, Mapping[str, Any]]) -> None:
    """Check every surface figure: the error after rotation over b, epsilon_1 and epsilon_2 of a design."""
    for i, raw in enumerate(surfaces):
        # held: a level of each other factor of the design
        where = f"rounds_decided_during_the_run.surface[{i}]"
        surface = _check_keys(raw, where, ("name", "title", "design"), ("held",))
        _check_figure_name(surface["name"], where)
        design = designs_by_name.get(surface["design"])
        columns = {declared_factors[f]["column"] for f in design["factors"]} if design else set()
        if not set(_SURFACE_COLUMNS) <= columns:
            raise ConfigError(f"{where}.design: a declared design that varies b, epsilon_1 and epsilon_2")
        others = {f for f in design["factors"] if declared_factors[f]["column"] not in _SURFACE_COLUMNS}
        held = surface.get("held", {})
        if (not isinstance(held, Mapping) or set(held) != others
                or any(v not in declared_factors[n]["levels"] for n, v in held.items())):
            raise ConfigError(f"{where}.held: one level for each other factor of the design ({sorted(others)})")


def _check_setting_diagnostics(blocks: Iterable[Mapping[str, Any]], designs_by_name: Mapping[str, Mapping[str, Any]],
                               declared_factors: Mapping[str, Mapping[str, Any]]) -> None:
    """Check every setting-diagnostics block: one setting of a design, a level (declared or extension) of each factor."""
    for i, raw in enumerate(blocks):
        # remaining_exact_weight: the FCI weight per state the runs never diagonalized
        where = f"rounds_decided_during_the_run.setting_diagnostics[{i}]"
        # figures_ranked_by_exact_weight: the figures per UCSF state ranked by its exact weight (drawn unless false; the csv files unchanged)
        block = _check_keys(raw, where, ("name", "title", "design", "held"),
                            ("remaining_exact_weight", "remaining_exact_weight_per_round", "figures_ranked_by_exact_weight"))
        _check_figure_name(block["name"], where)
        design = designs_by_name.get(block["design"])
        held = block.get("held", {})
        if design is None or not isinstance(held, Mapping) or set(held) != set(design["factors"]) or any(
                v not in _declared_and_extension_levels(declared_factors[n]) for n, v in held.items()):
            raise ConfigError(f"{where}: a declared design and, in held, one level (declared or extension) for each of its factors")
        _check_true_or_false(block, "remaining_exact_weight", where)
        _check_true_or_false(block, "figures_ranked_by_exact_weight", where)
        # remaining_exact_weight_per_round: that weight after every round, as points or as a heat map of state against round
        per_round = block.get("remaining_exact_weight_per_round")
        if per_round is not None and (per_round not in ("points", "heat_map") or not block.get("remaining_exact_weight", False)):
            raise ConfigError(f'{where}.remaining_exact_weight_per_round must be "points" or "heat_map", and only with remaining_exact_weight')


def _check_benchmark_after_every_round(blocks: Iterable[Mapping[str, Any]], designs_by_name: Mapping[str, Mapping[str, Any]],
                                       declared_factors: Mapping[str, Mapping[str, Any]]) -> None:
    """Check every benchmark-after-every-round block: one setting (a level of each factor but b), the b levels, the curves."""
    names: set[str] = set()
    for i, raw in enumerate(blocks):
        where = f"rounds_decided_during_the_run.benchmark_after_every_round[{i}]"
        block = _check_keys(raw, where, ("name", "title", "design", "held", "b_levels", "benchmark_curves"))
        if not re.fullmatch(r"[a-z0-9_]+", str(block["name"])) or block["name"] in names:
            raise ConfigError(f"{where}.name must be lowercase letters, digits and underscores (it names the figure files), one per block")
        names.add(block["name"])
        design = designs_by_name.get(block["design"])
        b = (next((f for f in design["factors"] if declared_factors[f]["column"] == "shots_per_round_policy_fixed_shots"), None)
             if design else None)
        held = block.get("held", {})
        if design is None or b is None or not isinstance(held, Mapping) or set(held) != set(design["factors"]) - {b} or any(
                v not in _declared_and_extension_levels(declared_factors[n]) for n, v in held.items()):
            raise ConfigError(f"{where}: a declared design with a b factor and, in held, one level (declared or extension) for each of its "
                              "other factors")
        levels = _declared_and_extension_levels(declared_factors[b])
        if not isinstance(block["b_levels"], list) or not block["b_levels"] or len(set(block["b_levels"])) != len(block["b_levels"]) or any(
                v not in levels for v in block["b_levels"]):
            raise ConfigError(f"{where}.b_levels: a list of distinct levels of {b} ({levels})")
        listed = block["benchmark_curves"]
        if not isinstance(listed, list) or len(set(map(str, listed))) != len(listed) or any(c not in NAMES for c in listed):
            raise ConfigError(f"{where}.benchmark_curves: a list of distinct baselines ({', '.join(NAMES)})")


def _check_policies_after_every_round(blocks: Iterable[Mapping[str, Any]], designs_by_name: Mapping[str, Mapping[str, Any]],
                                      declared_factors: Mapping[str, Mapping[str, Any]], conditions: set[str] | None) -> None:
    """Check every policies-after-every-round block: arms, each a design at one level of each of its factors, and the curves."""
    names: set[str] = set()
    for i, raw in enumerate(blocks):
        where = f"rounds_decided_during_the_run.policies_after_every_round[{i}]"
        # line_width: the arms' curves, points; one_figure_per_system: also a one-panel figure per system (owner, 2026-12-10)
        block = _check_keys(raw, where, ("name", "title", "arms", "benchmark_curves"), ("inset", "marker_size", "legend_columns", "notes", "folder",
                                                                                         "paired_costs_by_system", "line_width", "one_figure_per_system"))
        width = block.get("line_width", 1.0)
        if isinstance(width, bool) or not isinstance(width, (int, float)) or not 0 < width <= 5:
            raise ConfigError(f"{where}.line_width: a number of points in (0, 5]")
        _check_true_or_false(block, "one_figure_per_system", where)
        if "paired_costs_by_system" in block:
            if not isinstance(block["paired_costs_by_system"], bool):
                raise ConfigError(f"{where}.paired_costs_by_system: a boolean")
            if block["paired_costs_by_system"] and (block["benchmark_curves"] or block.get("inset", True)):
                raise ConfigError(f"{where}.paired_costs_by_system requires inset = false and no benchmark_curves")
        if not re.fullmatch(r"[a-z0-9_]+", str(block["name"])) or block["name"] in names:
            raise ConfigError(f"{where}.name must be lowercase letters, digits and underscores (it names the figure files), one per block")
        names.add(block["name"])
        if not isinstance(block["arms"], list) or len(block["arms"]) < 2:
            raise ConfigError(f"{where}.arms: a list of two or more arms")
        for k, raw_arm in enumerate(block["arms"]):
            if not isinstance(raw_arm.get("left_out_when_fixed_conditions_in_caption", False), bool):
                raise ConfigError(f"{where}.arms[{k}].left_out_when_fixed_conditions_in_caption: a boolean")
            if not isinstance(raw_arm.get("note", ""), str):
                raise ConfigError(f"{where}.arms[{k}].note: a string, a box line drawn only with the arm")
            if "experiment" in raw_arm:
                # an arm of any declared experiment (the ablation arms to come), selected by run-column values
                arm = _check_keys(raw_arm, f"{where}.arms[{k}]", ("label", "experiment"),
                                  ("knobs", "role", "fixed_total_shots", "left_out_when_fixed_conditions_in_caption", "note"))
                named = [arm["experiment"]] if isinstance(arm["experiment"], str) else list(arm["experiment"])      # one experiment, or several joined
                if conditions is not None and not set(named) <= conditions:
                    raise ConfigError(f"{where}.arms[{k}].experiment: not a declared experiment ({arm['experiment']})")
                _check_columns(arm.get("knobs", {}), _RUN_COLUMNS, f"{where}.arms[{k}].knobs")
                continue
            arm = _check_keys(raw_arm, f"{where}.arms[{k}]", ("label", "design", "held"),
                              ("role", "left_out_when_fixed_conditions_in_caption", "note"))
            design = designs_by_name.get(arm["design"])
            held = arm["held"]
            if design is None or not isinstance(held, Mapping) or set(held) != set(design["factors"]) or any(
                    v not in _declared_and_extension_levels(declared_factors[n]) for n, v in held.items()):
                raise ConfigError(f"{where}.arms[{k}]: a declared design and, in held, one level (declared or extension) for each of its "
                                  "factors, or an experiment with knobs")
        from .plots import HEADLINE_STYLES      # here: plots imports this module
        for k, raw_arm in enumerate(block["arms"]):
            if "role" in raw_arm and raw_arm["role"] not in HEADLINE_STYLES:
                raise ConfigError(f"{where}.arms[{k}].role: one of {sorted(HEADLINE_STYLES)}")
        listed = block["benchmark_curves"]
        if not isinstance(listed, list) or len(set(map(str, listed))) != len(listed) or any(c not in NAMES for c in listed):
            raise ConfigError(f"{where}.benchmark_curves: a list of distinct baselines ({', '.join(NAMES)}), possibly empty")


def _check_rounds_decided_during_the_run(top: Mapping[str, Any], tags: set[str], conditions: set[str] | None) -> None:
    """Check ``[rounds_decided_during_the_run]``: runs whose rounds and shots per round are decided during the run."""
    section = _check_keys(top["rounds_decided_during_the_run"], "rounds_decided_during_the_run", (), _ROUNDS_DECIDED_DURING_THE_RUN_KEYS)
    _check_rounds_settings(section, top)
    factor_names = _check_factors(section.get("factor", []))
    _check_designs(section.get("design", []), factor_names, conditions)
    # arms: a name -> an experiment and run-column values selecting a cell; a decision compares arms, or a factor's levels
    arms = section.get("arms", {})
    _check_arms(arms, tags, conditions)
    design_factors = {design["name"]: set(design["factors"]) for design in section.get("design", [])}
    _check_decisions(section.get("decision", []), factor_names, arms, design_factors)
    _check_figure_groups(section.get("figure", []), conditions)
    declared_factors = {factor["name"]: factor for factor in section.get("factor", [])}
    _check_trajectories(section.get("trajectory", []), declared_factors, conditions)
    designs_by_name = {design["name"]: design for design in section.get("design", [])}
    _check_surfaces(section.get("surface", []), designs_by_name, declared_factors)
    _check_setting_diagnostics(section.get("setting_diagnostics", []), designs_by_name, declared_factors)
    _check_benchmark_after_every_round(section.get("benchmark_after_every_round", []), designs_by_name, declared_factors)
    _check_policies_after_every_round(section.get("policies_after_every_round", []), designs_by_name, declared_factors, conditions)


def _check_power(raw: Mapping[str, Any]) -> None:
    """Check ``[power]``: the filter, the rotations and the number of levels of each crossed factor."""
    power = _check_keys(raw, "power", ("filter",), ("pp_rot", "levels"))
    _check_columns(power["filter"], _RUN_COLUMNS, "power.filter")
    if not power.get("pp_rot", ["none"]) or not all(isinstance(v, str) for v in power.get("pp_rot", [])):
        raise ConfigError("power.pp_rot must be a list of rotation names, most preferred first")
    levels = _check_keys(power.get("levels", dict.fromkeys(POWER_FACTORS, 1)), "power.levels", POWER_FACTORS)
    if any(not isinstance(v, int) or v < 1 for v in levels.values()):
        raise ConfigError("power.levels must give the number of levels (>= 1) of each crossed factor")


def _check_analysis(top: Mapping[str, Any], frames: set[str], tags: set[str], conditions: set[str] | None = None,
                    angle_sources: list[str] | None = None) -> None:
    """Check the analysis sections, which the analysis modules read unchecked; ``tags`` are tag columns a contrast may use."""
    if "benchmark" in top:
        _check_benchmark(top["benchmark"], frames, tags, conditions)
    _check_contrasts(top, tags, conditions, angle_sources)
    for i, raw in enumerate(top.get("parity", [])):
        _check_parity(raw, f"parity[{i}]", tags)
    if "diagnostics" in top:
        _check_diagnostics(top["diagnostics"])
    if "rounds_decided_during_the_run" in top:
        _check_rounds_decided_during_the_run(top, tags, conditions)
    if "power" in top:
        _check_power(top["power"])


def _parse_exclude(value: Any) -> tuple[str, ...]:
    """The directory-name tokens a study's loaders skip."""
    if isinstance(value, str) or not all(isinstance(v, str) and v for v in value):
        raise ConfigError("study.exclude_dirs must be a list of non-empty strings")
    return tuple(value)


def load_study(path: str | Path) -> Study:
    """The study a TOML file declares, checked; ConfigError on anything malformed, inconsistent or missing on disk."""
    path = Path(path)
    with path.open("rb") as handle:
        raw = tomllib.load(handle)
    top = _check_keys(raw, path.name, ("study", "systems"), ("experiment", "labels") + ANALYSIS_SECTIONS)
    study_table = _check_keys(top["study"], "study", ("name", "label"),
                              ("chem_acc_ha", "min_shots", "timezone", "output_dir", "exclude_dirs", "stage_outputs",
                               "export_subspace_ground_states", "sweep_root", "name_knobs", "fixed_conditions", "held_fixed",
                               "fixed_conditions_in_caption"))
    _check_true_or_false(study_table, "fixed_conditions_in_caption", "study")
    if not isinstance(study_table.get("held_fixed", {}), dict) or set(study_table.get("held_fixed", {})) - set(KNOBS):
        raise ConfigError(f"study.held_fixed must map registry knobs to one value each, e.g. {{ rounds = 3, window = 1 }}; "
                          f"known {sorted(KNOBS)}")
    unknown = sorted(set(study_table.get("name_knobs", ())) - set(KNOBS))
    if unknown:
        raise ConfigError(f"study.name_knobs: unknown knob(s) {unknown}; known {sorted(KNOBS)}")

    systems = {name: _parse_system(name, raw_system) for name, raw_system in top["systems"].items()}
    seen: dict[str, str] = {}
    for system in systems.values():
        for frame, paths in system.frames.items():
            for fcidump in paths:
                if fcidump in seen:
                    raise ConfigError(f"FCIDUMP {fcidump} is listed twice ({seen[fcidump]} and {system.name}.{frame})")
                seen[fcidump] = f"{system.name}.{frame}"

    default_resources = _parse_resources({}, "resources")
    experiments: dict[str, Experiment] = {}
    dirs: dict[str, str] = {}
    for i, raw_experiment in enumerate(top.get("experiment", [])):
        where = f"experiment[{i}]"
        stored = "dir" in raw_experiment and raw_experiment.get("generate") is not True
        experiment = (_parse_legacy(raw_experiment, where, systems, default_resources) if stored
                      else _parse_generated(raw_experiment, where, study_table, systems))
        if experiment.name in experiments or experiment.path in dirs:
            raise ConfigError(f"{where}: experiment {experiment.name!r} ({experiment.path}) is declared twice; give one of them "
                              "another knob value or a `suffix`")
        experiments[experiment.name] = experiment
        dirs[experiment.path] = experiment.name
    seed_errors = seed_reference_pairing_errors_of_the_study(experiments.values())
    if seed_errors:
        raise ConfigError("seed determinants and their names: " + "; ".join(seed_errors))
    frames = {frame for system in systems.values() for frame in system.frames}
    tags = {tag for experiment in experiments.values() for tag in experiment.tags}
    _check_analysis(top, frames, tags, set(experiments), declared_angle_sources(experiments))
    study = Study(
        name=study_table["name"], label=study_table["label"], source=path.resolve(),
        chem_acc_ha=float(study_table.get("chem_acc_ha", DEFAULT_CHEM_ACC_HA)),
        min_shots=int(study_table.get("min_shots", 0)),
        timezone=ZoneInfo(study_table.get("timezone", DEFAULT_TIMEZONE)),
        output_dir=REPO_ROOT / study_table.get("output_dir", f"results/{study_table['name']}"),
        sweep_root=repo_relative(study_table["sweep_root"]) if study_table.get("sweep_root") else None,
        exclude_dirs=_parse_exclude(study_table.get("exclude_dirs", DEFAULT_EXCLUDE)),
        systems=_frozen(systems), experiments=_frozen(experiments), labels=_frozen(top.get("labels", {})),
        sections=_frozen({k: top[k] for k in ANALYSIS_SECTIONS if k in top}),
        fixed_conditions=tuple(str(line) for line in study_table.get("fixed_conditions", ())),
        fixed_conditions_in_caption=bool(study_table.get("fixed_conditions_in_caption", False)),
        held_fixed=_frozen(dict(study_table.get("held_fixed", {}))),
    )
    named = study.sections.get("benchmark", {}).get("qsense", {}).get("experiment")
    for name in ([] if named is None else [named] if isinstance(named, str) else named):      # one experiment name, or a list of them
        study.experiment(name)     # ConfigError unless it names exactly one experiment
    return study
