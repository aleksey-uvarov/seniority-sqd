"""Study configuration: one TOML file per system family (see ``studies/*.toml``).

A study names its physical systems, each with its orbital frames, and its experiments.
A frame is one set of integrals and may list several FCIDUMP files holding it; the first
one is the file new sweeps use. An experiment is one results directory, and it serves
both generating data and reading it:

- ``generate = false`` + ``dir``: existing data, read only; named by its directory.
- otherwise a knob grid the orchestrator (``sqdlab.sweep``) can run. Its directory
  ``<study.sweep_root>/<name>`` is named by concatenating every knob fixed in the entry
  (``Experiment.name``). Knobs given as lists are swept; lists one driver call cannot sweep
  (e.g. ``senset``) become one group subdirectory per value (``Experiment.groups``).
  An entry that declares a knob main.py no longer has (``Knob.declared_by_stored_studies``:
  the growth schedule, the donor source) loads and reports its stored
  records as before; ``sqdlab.sweep.plan`` refuses to run it.

Sections this module does not model (``benchmark``, ``ablation``, ``comparison``, ``power``, ``parity``,
``diagnostics``) are kept
verbatim in ``Study.sections`` after their keys are checked (allowed keys, and column names
against ``sqdlab.columns``); any other unknown key is an error, so a typo cannot silently
drop a setting. Every knob value is validated against the registry. Paths are repo-relative.
"""
from __future__ import annotations

import re
import tomllib
from collections.abc import Mapping
from dataclasses import dataclass, field
from itertools import product
from pathlib import Path
from types import MappingProxyType
from typing import Any, Literal
from zoneinfo import ZoneInfo

from .columns import LEGACY_COLUMNS, REFERENCE, RESERVED, RUN_COLUMNS, UCJ_COLUMNS
from .layout import REPO_ROOT, repo_relative
from en_csf_angle_options import en_csf_angle_option_errors

from .registry import KNOBS, METHODS, UCJ_KNOBS, Knob, KnobValues, SchemaError, applicable_knobs, in_round_stem

DEFAULT_EXCLUDE = ("_STALE_", "_pre_phasefix", "_cache_warmup", "ucsf_cache", "_archive")
DEFAULT_CHEM_ACC_HA = 1.6e-3
DEFAULT_TIMEZONE = "America/Toronto"
ANALYSIS_SECTIONS = ("benchmark", "ablation", "comparison", "power", "parity", "diagnostics", "rounds_decided_during_the_run")
# An ablation flips one knob on/off (figure, table, tests); a comparison sets categorical variants of one knob (figure, table). Each section's
# figures go to the ``figures/`` subfolder named here.
CONTRAST_FAMILY = {"ablation": "ablations", "comparison": "diagnostics"}
CONTRAST_SECTIONS = tuple(CONTRAST_FAMILY)


def contrast_name(section: str, spec: Mapping[str, Any]) -> str:
    """The file stem of a declaration's figures and table: ``ablation_<name>`` or ``comparison_<name>`` (an expanded ``by_angles``
    declaration carries its angle source in its name, :func:`angle_suffix`)."""
    return f"{section}_{spec['name']}"


def angle_suffix(angles: str) -> str:
    """``en-csf`` -> ``en_csf``: how an angle source enters the name of a per-angle declaration."""
    return angles.replace("-", "_")


def declared_angle_sources(experiments: Mapping[str, Experiment]) -> list[str]:
    """The pair-amplitude (angle) sources the generated experiments sweep, in declaration order."""
    return list(dict.fromkeys(a for exp in experiments.values() for a in exp.knobs.get("angles", ())))


def held_fixed_in(study: Study, spec: Mapping[str, Any]) -> Mapping[str, Any]:
    """``spec`` with the study's ``held_fixed`` settings (e.g. R = 3, W = 1): each joins its filter, and leaves its blocks and interaction, unless
    it is the factor or the declaration's own filter already sets it. One setting varies per figure; the others stay at the study's default."""
    fixed = {k: v for k, v in study.held_fixed.items() if k != spec["factor"] and k not in spec.get("filter", {})}
    if not fixed:
        return spec
    out = {**spec, "filter": {**spec.get("filter", {}), **{k: [v] for k, v in fixed.items()}},
           "blocks": [b for b in spec.get("blocks", []) if b not in fixed]}
    if out.get("interaction") in fixed:
        del out["interaction"]
    return out


def contrast_specs(study: Study, section: str) -> list[Mapping[str, Any]]:
    """The declarations of ``section`` with ``by_angles = true`` expanded: one per angle source the experiments declare, named
    ``<name>_<angle source>`` and filtered to it (by the ``angles`` knob, so no experiment name can go stale). Other declarations pass. Every
    declaration first gets the study's ``held_fixed`` settings (:func:`held_fixed_in`)."""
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
DEFAULT_JOBS = {"sampling": {"default": 10, "uniform": 5}, "processing": {"default": 4}, "ucj": {"default": 4}}
Driver = Literal["qsense", "ucj"]


class ConfigError(ValueError):
    """A study TOML that is malformed, inconsistent, or points at files that do not exist."""


def _frozen(mapping: Mapping[str, Any]) -> Mapping[str, Any]:
    return MappingProxyType(dict(mapping))


@dataclass(frozen=True)
class System:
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
    """``cores``/``max_concurrent`` ``None`` = all cores / one driver per method."""
    cores: int | None
    max_concurrent: int | None
    jobs: Mapping[str, Mapping[str, int]]      # stage -> method (or "default") -> driver --n-jobs target

    def jobs_for(self, stage: str, method: str) -> int:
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

    def cell_knobs(self, group: Group, method: str) -> KnobValues:
        """Knob values of one (group, method) driver call; method settings override the
        experiment's, split knobs take the group's value, processing knobs come from ``post``."""
        return {**self.knobs, **self.method_knobs.get(method, {}), **group.knobs, **(self.post or {})}


@dataclass(frozen=True)
class Study:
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
    fixed_conditions: tuple[str, ...] = ()     # lines for the box every figure carries (what the data cannot tell: electrons, orbitals, basis, ...)
    fixed_conditions_in_caption: bool = False     # the box's lines go to each figure's .tex caption instead of the figure (owner, 2026-10-26)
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
    missing = [k for k in required if k not in table]
    unknown = sorted(set(table) - set(required) - set(optional))
    if missing:
        raise ConfigError(f"{where}: missing key(s) {missing}")
    if unknown:
        raise ConfigError(f"{where}: unknown key(s) {unknown}; allowed {sorted(required + optional)}")
    return dict(table)


def _existing(path: str, where: str) -> str:
    rel = repo_relative(path)
    if not (REPO_ROOT / rel).exists():
        raise ConfigError(f"{where}: path {rel!r} does not exist")
    return rel


_EN_CSF_ANGLE_OPTION_KNOBS = ("en_csf_angle_reference", "en_csf_angle_cap_magnitude")


_EN_CSF_ANGLE_RULE_KNOBS = ("angles", "avo", "enforce_spin_symmetry", "sector_admission_scorer", *_EN_CSF_ANGLE_OPTION_KNOBS)


def _en_csf_angle_option_errors(exp: "Experiment") -> list[str]:
    """en_csf_angle_options.en_csf_angle_option_errors over every driver call of a generated experiment (each value
    combination of the knobs it reads). A declared angle-option value that no combination can run is an error, so a
    misdeclared arm fails at study load instead of running nothing; combinations that are invalid only as a cross product
    are dropped by the driver, as any other."""
    defaults = {"angles": ("mp2",), "avo": (False,), "enforce_spin_symmetry": (False,), "sector_admission_scorer": (None,),
                **{name: (KNOBS[name].read({}),) for name in _EN_CSF_ANGLE_OPTION_KNOBS}}
    usable = {(name, value): False for name in _EN_CSF_ANGLE_OPTION_KNOBS for value in exp.knobs.get(name, ())}
    errors_of_value: dict[tuple[str, Any], set[str]] = {key: set() for key in usable}
    for group in exp.groups:
        for method in exp.methods:
            cell = applicable_knobs(exp.cell_knobs(group, method), method)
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
    out = {}
    for name, value in table.items():
        if name not in knobs:
            raise ConfigError(f"{where}: unknown knob {name!r}; known {sorted(knobs)}")
        values = value if isinstance(value, list) else [value]
        if name in _EN_CSF_ANGLE_OPTION_KNOBS and knobs is KNOBS:
            # the knobs read legacy values from records as current ones; a declaration must name a current one, since a
            # legacy value names runs made under an older pi/4 cap rule (en_csf_angle_options.LEGACY_EN_CSF_ANGLE_REFERENCES)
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
    t = _check_keys(raw, f"systems.{name}", ("label", "nelec", "frames"),
                    ("spin", "reference_energy", "af_blocks", "geometry"))
    if len(t["nelec"]) != 2:
        raise ConfigError(f"systems.{name}.nelec must be [n_alpha, n_beta]")
    frames = {}
    for frame, paths in t["frames"].items():
        paths = [paths] if isinstance(paths, str) else list(paths)
        if not paths:
            raise ConfigError(f"systems.{name}.frames.{frame} lists no FCIDUMP")
        frames[frame] = tuple(_existing(p, f"systems.{name}.frames.{frame}") for p in paths)
    if not frames:
        raise ConfigError(f"systems.{name}.frames is empty")
    af = t.get("af_blocks")
    if af is not None and len(af) != 2:
        raise ConfigError(f"systems.{name}.af_blocks must be two orbital lists")
    return System(name=name, label=t["label"], nelec=(int(t["nelec"][0]), int(t["nelec"][1])),
                  spin=int(t.get("spin", 0)), frames=_frozen(frames), reference_energy=t.get("reference_energy"),
                  geometry=str(t.get("geometry", name)),
                  af_blocks=None if af is None else (tuple(map(int, af[0])), tuple(map(int, af[1]))))


def _parse_resources(raw: Mapping[str, Any], where: str) -> Resources:
    r = _check_keys(raw, where, (), ("cores", "max_concurrent", "jobs"))
    jobs = {stage: dict(table) for stage, table in DEFAULT_JOBS.items()}
    for stage, table in r.get("jobs", {}).items():
        if stage not in jobs:
            raise ConfigError(f"{where}.jobs: unknown stage {stage!r}; use {sorted(jobs)}")
        bad = sorted(set(table) - set(METHODS) - {"default"})
        if bad:
            raise ConfigError(f"{where}.jobs.{stage}: unknown method(s) {bad}")
        if any(int(v) < 1 for v in table.values()):
            raise ConfigError(f"{where}.jobs.{stage}: job counts must be >= 1")
        jobs[stage].update({k: int(v) for k, v in table.items()})
    for key in ("cores", "max_concurrent"):
        if key in r and int(r[key]) < 1:
            raise ConfigError(f"{where}.{key} must be >= 1 (omit it for the default)")
    return Resources(r.get("cores"), r.get("max_concurrent"),
                     _frozen({stage: _frozen(table) for stage, table in jobs.items()}))


def _parse_replicates(value: Any, where: str) -> tuple[int, ...]:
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
    """Knobs with several values that one driver call cannot sweep: each value gets its own
    group. A sampling call sweeps only knobs main.py writes into its round-file names."""
    return [name for name, values in knobs.items() if len(values) > 1 and (
        not KNOBS[name].listable
        or (KNOBS[name].stage == "sampling" and not all(in_round_stem(KNOBS[name], m) for m in methods)))]


def _groups(systems: tuple[str, ...], knobs: KnobValues, split: list[str], knob_table: Mapping[str, Knob]
            ) -> tuple[Group, ...]:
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
    """``<study>[_<system>+...]_<frame>[_ucj]_<fixed knob tokens in registry order>[_<suffix>]``. With ``name_knobs`` (``[study] name_knobs``)
    only those knobs are named and the systems are left out; a named knob whose values split the experiment into groups (``split``) is
    named by all its values, e.g. ``sen6-8-10+8-10``. The run records keep every knob."""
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
            parts.append("+".join([first, *(t[len(prefix):].lstrip("-") for t in rest)]))
    if suffix:
        parts.append(suffix)
    return "_".join(parts)


_LEGACY_KEYS = ("dir", "generate", "label", "tags", "driver", "frame", "systems")
_GENERATED_KEYS = ("label", "tags", "driver", "frame", "system", "systems", "methods", "replicates", "knobs",
                   "method_knobs", "post", "pp_label", "cache_dir", "seed_salt", "resources", "stage_outputs",
                   "export_subspace_ground_states", "suffix", "generate")


def _parse_tags(raw: Mapping[str, Any], where: str) -> Mapping[str, Any]:
    tags = dict(raw)
    clash = sorted(set(tags) & RESERVED)
    if clash:
        raise ConfigError(f"{where}.tags shadow run-table columns {clash}")
    return _frozen(tags)


def _parse_legacy(raw: Mapping[str, Any], where: str, systems: Mapping[str, System],
                  resources: Resources) -> Experiment:
    t = _check_keys(raw, where, ("dir", "generate"), _LEGACY_KEYS)
    if t["generate"] is not False:
        raise ConfigError(f"{where}: an entry with `dir` is existing data; set generate = false")
    driver = t.get("driver", "qsense")
    frame = t.get("frame")
    if driver == "ucj" and frame is None:
        raise ConfigError(f"{where}: UCJ CSVs record no FCIDUMP path, so declare the `frame` they ran in")
    if frame is not None and not any(frame in s.frames for s in systems.values()):
        raise ConfigError(f"{where}.frame {frame!r} is not a frame of any system")
    path = _existing(t["dir"], f"{where}.dir")
    name = Path(path).name
    names = tuple(t.get("systems", systems))
    if set(names) - set(systems):
        raise ConfigError(f"{where}: unknown systems {set(names) - set(systems)}")
    return Experiment(name=name, path=path, label=t.get("label", name), driver=driver, generate=False,
                      tags=_parse_tags(t.get("tags", {}), where), frame=frame, systems=names, methods=(),
                      replicates=(), knobs=_frozen({}), method_knobs=_frozen({}), post=None, pp_label=None,
                      cache_dir=None, seed_salt="", resources=resources, stage_outputs=False)


def _parse_generated(raw: Mapping[str, Any], where: str, study: Mapping[str, Any], systems: Mapping[str, System]
                     ) -> Experiment:
    required = ("frame", "replicates", "knobs") + (("methods",) if raw.get("driver", "qsense") == "qsense" else ())
    t = _check_keys(raw, where, required, _GENERATED_KEYS)
    if t.get("generate", True) is not True:
        raise ConfigError(f"{where}: generate = false needs the `dir` of the existing data")
    if study.get("sweep_root") is None:
        raise ConfigError(f"{where}: set study.sweep_root, the directory generated experiments go in")
    driver: Driver = t.get("driver", "qsense")
    if driver not in ("qsense", "ucj"):
        raise ConfigError(f"{where}.driver must be 'qsense' or 'ucj'")
    if ("system" in t) == ("systems" in t):
        raise ConfigError(f"{where}: give exactly one of `system` or `systems`")
    names = (t["system"],) if "system" in t else tuple(t["systems"])
    for system in names:
        if system not in systems:
            raise ConfigError(f"{where}: system {system!r} is not declared")
        if t["frame"] not in systems[system].frames:
            raise ConfigError(f"{where}: system {system!r} has no frame {t['frame']!r}")
    replicates = _parse_replicates(t["replicates"], f"{where}.replicates")
    resources = _parse_resources(t.get("resources", {}), f"{where}.resources")
    salt = str(t.get("seed_salt", study["name"]))
    common = dict(label=t.get("label"), driver=driver, generate=True, tags=_parse_tags(t.get("tags", {}), where),
                  frame=t["frame"], systems=names, replicates=replicates, seed_salt=salt, resources=resources,
                  stage_outputs=bool(t.get("stage_outputs", study.get("stage_outputs", False))),
                  export_subspace_ground_states=bool(t.get("export_subspace_ground_states",
                                                           study.get("export_subspace_ground_states", False))))
    if driver == "ucj":
        extra = sorted({"methods", "method_knobs", "post", "pp_label", "cache_dir"} & set(t))
        if extra:
            raise ConfigError(f"{where}: UCJ experiments take no {extra}")
        knobs = _knob_values(t["knobs"], f"{where}.knobs", UCJ_KNOBS)
        post, methods, method_knobs, groups = None, (), {}, _groups(names, knobs, [], UCJ_KNOBS)
        fixed = {k: v for k, v in knobs.items() if len(v) == 1}
        name = experiment_name(study["name"], names, t["frame"], driver, fixed, t.get("suffix"), UCJ_KNOBS)
        cache_dir = None
    else:
        methods = tuple(t["methods"])
        if len(methods) != len(set(methods)):
            raise ConfigError(f'{where}.methods contains duplicates')
        unknown = sorted(set(methods) - set(METHODS))
        if unknown or not methods:
            raise ConfigError(f"{where}.methods: unknown or empty {unknown}; known {sorted(METHODS)}")
        knobs = _knob_values(t["knobs"], f"{where}.knobs")
        method_knobs = {m: _knob_values(v, f"{where}.method_knobs.{m}") for m, v in t.get("method_knobs", {}).items()}
        if set(method_knobs) - set(methods):
            raise ConfigError(f"{where}.method_knobs names methods outside {where}.methods")
        post = _knob_values(t["post"], f"{where}.post") if "post" in t else None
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
        name = experiment_name(study["name"], names, t["frame"], driver, fixed, t.get("suffix"), KNOBS,
                               tuple(study["name_knobs"]) if "name_knobs" in study else None, {k: knobs[k] for k in split})
        if not t.get("cache_dir"):
            raise ConfigError(f"{where}: set cache_dir (the UCSF cache the warm-up stage fills)")
        cache_dir = repo_relative(t["cache_dir"])
    path = f"{repo_relative(study['sweep_root'])}/{name}"
    experiment = Experiment(name=name, path=path, methods=methods, knobs=knobs, method_knobs=_frozen(method_knobs),
                            post=post, pp_label=t.get("pp_label"), cache_dir=cache_dir, groups=groups,
                            **{**common, "label": common["label"] or name})
    if driver == "qsense":
        errors = _en_csf_angle_option_errors(experiment)
        if errors:
            raise ConfigError(f"{where}: invalid en-csf angle options: " + "; ".join(errors))
    return experiment


# columns an analysis section can filter or model on: the run table (with its errors), the UCJ table
_RUN_COLUMNS = frozenset((*RUN_COLUMNS, *REFERENCE, *LEGACY_COLUMNS, "S2_headline", "scorer", "uniform_budget_share", "round1_share", "round1_budget_share", "sector_selection", "angle_reference", "angle_donor_source", "angle_method"))     # scorer: method, with _noamp for exact PT without amplitude access; uniform_budget_share: analysis.prepare
_UCJ_COLUMNS = frozenset((*UCJ_COLUMNS, *REFERENCE, "S2_headline"))


def _check_columns(names: Any, allowed: frozenset[str], where: str) -> None:
    unknown = sorted(set(names) - allowed)
    if unknown:
        raise ConfigError(f"{where}: unknown column(s) {unknown}")


EXACT_PT_VARIANTS = (False, True, "both")      # [benchmark] exact_pt_amplitude_access: exact PT without / with amplitude access, or both


def _check_analysis(top: Mapping[str, Any], frames: set[str], tags: set[str], conditions: set[str] | None = None,
                    angle_sources: list[str] | None = None) -> None:
    """Keys of ``[benchmark.*]``, ``[[ablation]]``, ``[[comparison]]``, ``[[parity]]``, ``[diagnostics]`` and ``[power]``; the analysis modules read them
    unchecked, so a typo would otherwise be ignored. ``tags`` are the experiments' tag columns, which an
    ablation may use as a factor."""
    if "benchmark" in top:
        b = _check_keys(top["benchmark"], "benchmark", (), ("label", "qsense", "ucj", "hci", "figures", "variants", "exact_pt_amplitude_access",
                                                            "fixed_sectors", "flat_draws_within_each_state",
                                                            "uniform_shots_over_active_states", "uniform_senset",
                                                            "headline_caption_note"))
        if not isinstance(b.get("uniform_senset", ""), str):
            raise ConfigError("benchmark.uniform_senset must be a seniority set such as \"0-2-4-6\": the uniform curve's, when it is not the headline's")
        if not isinstance(b.get("headline_caption_note", ""), str):
            raise ConfigError("benchmark.headline_caption_note must be a string: sentences the two headline figures' captions end with")
        variant = b.get("exact_pt_amplitude_access", False)
        if not (isinstance(variant, bool) or variant == "both"):
            raise ConfigError(f"benchmark.exact_pt_amplitude_access must be one of {list(EXACT_PT_VARIANTS)} (false: exact PT without amplitude access, "
                              "true: with it, \"both\": both variants)")
        if "amp_access" in b.get("qsense", {}):
            raise ConfigError("benchmark.qsense.amp_access is set by benchmark.exact_pt_amplitude_access; declare it there")
        if "figures" in b:
            f = _check_keys(b["figures"], "benchmark.figures", (), ("by_angles", "by_scorer", "filter", "drop_replicate_points", "font_scale"))
            if not all(isinstance(f.get(key, True), bool) for key in ("by_angles", "by_scorer", "drop_replicate_points")):
                raise ConfigError("benchmark.figures.by_angles, by_scorer and drop_replicate_points must be true or false")
            scale = f.get("font_scale", 1.15)
            if isinstance(scale, bool) or not isinstance(scale, (int, float)) or not 0 < scale <= 5:
                raise ConfigError("benchmark.figures.font_scale must be a number in (0, 5]: every text size of the figures, 1.15 by default")
            _check_columns(f.get("filter", {}), _RUN_COLUMNS | tags, "benchmark.figures.filter")
        if "variants" in b:
            v = _check_keys(b["variants"], "benchmark.variants", (), ("knobs_held_at_headline", "excluded_values"))
            if not isinstance(v.get("knobs_held_at_headline", []), list) or not isinstance(v.get("excluded_values", {}), dict):
                raise ConfigError("benchmark.variants: knobs_held_at_headline is a list of run columns, excluded_values a table of run column -> values")
            _check_columns(v.get("knobs_held_at_headline", []), _RUN_COLUMNS | tags, "benchmark.variants.knobs_held_at_headline")
            _check_columns(v.get("excluded_values", {}), _RUN_COLUMNS | tags, "benchmark.variants.excluded_values")
        _check_columns(b.get("qsense", {}), _RUN_COLUMNS | {"experiment"}, "benchmark.qsense")
        # curves the headline figures draw beside the headline: adaptive sampling over a fixed set of sectors (owner, 2026-10-26), the
        # headline with flat draws within each state (owner, 2026-11-10) and the headline's sector admission with shots uniform over the
        # active states (owner, 2026-11-12)
        for curve, needs in (("fixed_sectors", "the experiment that funds every sector of its seniority set from round 1"),
                             ("flat_draws_within_each_state", "the experiment run with flat draws within each state"),
                             ("uniform_shots_over_active_states", "the experiment whose uniform_sectors runs it draws")):
            if curve not in b:
                continue
            f = b[curve]
            if "experiment" not in f:
                raise ConfigError(f"benchmark.{curve} needs `experiment`: {needs}")
            if "amp_access" in f:
                raise ConfigError(f"benchmark.{curve}.amp_access is set by benchmark.exact_pt_amplitude_access; declare it there")
            _check_columns(f, _RUN_COLUMNS | {"experiment"}, f"benchmark.{curve}")
            named = [f["experiment"]] if isinstance(f["experiment"], str) else list(f["experiment"])
            unknown = [] if conditions is None else sorted(set(named) - conditions)
            if unknown:
                raise ConfigError(f"benchmark.{curve}.experiment names no declared experiment: {unknown}")
        _check_columns(b.get("ucj", {}), _UCJ_COLUMNS | {"include_legacy", "rotated", "curve", "every_frame_in_figures"}, "benchmark.ucj")
        if not isinstance(b.get("ucj", {}).get("curve", {}), dict):
            raise ConfigError("benchmark.ucj.curve must be a table of UCJ columns (e.g. reps, split_spins) that fix the configuration of the benchmark curve")
        _check_columns(b.get("ucj", {}).get("curve", {}), _UCJ_COLUMNS, "benchmark.ucj.curve")
        if "pp_rot" in b.get("ucj", {}) and not b["ucj"].get("rotated", False):
            raise ConfigError("benchmark.ucj.pp_rot selects a rotation, so it needs benchmark.ucj.rotated = true (UCJ is otherwise unrotated)")
        if not isinstance(b.get("ucj", {}).get("rotated", False), bool):
            raise ConfigError("benchmark.ucj.rotated must be true or false")
        if not isinstance(b.get("ucj", {}).get("include_legacy", True), bool):
            raise ConfigError("benchmark.ucj.include_legacy must be true or false")
        if not isinstance(b.get("ucj", {}).get("every_frame_in_figures", False), bool):
            raise ConfigError("benchmark.ucj.every_frame_in_figures must be true or false")
        if "hci" in b:
            h = _check_keys(b["hci"], "benchmark.hci", ("frames", "eps"), ("seeds", "af_valid_frames", "tol", "lines", "labelled_eps", "singlet"))
            if not isinstance(h.get("singlet", False), bool):
                raise ConfigError("benchmark.hci.singlet must be true or false (true: the grid also with the singlet enforced, drawn beside it)")
            eps = h["eps"]
            lists = list(eps.values()) if isinstance(eps, dict) else [eps]
            if (isinstance(eps, dict) and set(eps) - {"hf", "af"}) or not all(
                    isinstance(v, list) and v and all(isinstance(e, (int, float)) and not isinstance(e, bool) and e > 0 for e in v) for v in lists):
                raise ConfigError("benchmark.hci.eps: a list of positive thresholds, or a table of one such list per seed (hf, af)")
            if not isinstance(h.get("lines", True), bool):
                raise ConfigError("benchmark.hci.lines must be true or false (false: markers only, no line through the HCI points)")
            if not (isinstance(h.get("labelled_eps", []), list) and all(isinstance(e, (int, float)) and e > 0 for e in h.get("labelled_eps", []))):
                raise ConfigError("benchmark.hci.labelled_eps: the thresholds whose HCI points carry a label in the headline dimension figures")
            for key in ("frames", "af_valid_frames"):
                unknown = sorted(set(h.get(key, ())) - frames)
                if unknown:
                    raise ConfigError(f"benchmark.hci.{key}: {unknown} are not frames of any system")
            if set(h.get("seeds", ("hf", "af"))) - {"hf", "af"}:
                raise ConfigError("benchmark.hci.seeds: use 'hf' and/or 'af'")
    names: set[str] = set()
    for section in CONTRAST_SECTIONS:
        for i, raw in enumerate(top.get(section, [])):
            where = f"{section}[{i}]"
            a = _check_keys(raw, where, ("name", "factor", "reference", "levels"),
                            ("filter", "match", "blocks", "interaction", "defined_by", "bars", "description", "dimension", "by_angles",
                             "curves_by", "folder"))
            if not all(isinstance(a.get(key, False), bool) for key in ("by_angles", "dimension")):
                raise ConfigError(f"{where}: by_angles and dimension must be true or false")
            expanded = [f"{a['name']}_{angle_suffix(angle)}" for angle in angle_sources or []] if a.get("by_angles") else [a["name"]]
            if a.get("by_angles") and (not expanded or a["factor"] == "angles" or "angles" in a.get("filter", {})):
                raise ConfigError(f"{where}: by_angles needs at least one declared angle source, and neither the factor nor the filter may fix `angles`")
            if any(not re.fullmatch(r"[A-Za-z0-9._-]+", str(n)) or n in names for n in expanded):
                raise ConfigError(f"{where}.name {a['name']!r} must be unique (across {' and '.join(CONTRAST_SECTIONS)}, also once expanded per angle "
                                  "source) and file-name safe (letters, digits, . _ -)")
            names.update(expanded)
            wanted = a.get("filter", {}).get("condition", [])
            unknown = [] if conditions is None else sorted(set([wanted] if isinstance(wanted, str) else wanted) - conditions)
            if unknown:
                raise ConfigError(f"{where}.filter.condition names no declared experiment: {unknown}")
            _check_columns([a["factor"], *a.get("blocks", ()), *a.get("match", ()), *a.get("filter", {}), *a.get("defined_by", ()),
                            *([a["interaction"]] if "interaction" in a else [])], _RUN_COLUMNS | tags, where)
            if a["factor"] in a.get("blocks", ()):
                raise ConfigError(f"{where}: the factor {a['factor']!r} cannot also be a block")
            if "curves_by" in a and a["curves_by"] not in a.get("blocks", ()):
                raise ConfigError(f"{where}: curves_by {a['curves_by']!r} must also be a block (each of its values is tested apart)")
            if "folder" in a and not re.fullmatch(r"[A-Za-z0-9_-]+", str(a["folder"])):
                raise ConfigError(f"{where}: folder must be one file-name safe word (e.g. tests)")
            if a["reference"] not in a["levels"] or len(a["levels"]) < 2:
                raise ConfigError(f"{where}: levels {a['levels']} must hold the reference {a['reference']!r} and another level")
    for i, raw in enumerate(top.get("parity", [])):
        where = f"parity[{i}]"
        p = _check_keys(raw, where, ("name", "notebook", "keys"), ("filter", "values", "note", "recode"))
        _existing(p["notebook"], f"{where}.notebook")
        _check_columns(p.get("filter", {}), _RUN_COLUMNS | tags, where + ".filter")
        _check_columns(p["keys"].values(), _RUN_COLUMNS | {"mean_dim", "geom_mean", "n"}, where + ".keys")
    if "diagnostics" in top:
        d = _check_keys(top["diagnostics"], "diagnostics", (),
                        ("baseline_state_analyses", "dmrg_bond_dims", "preparation_state_analyses", "statistical_and_sampling_figures", "subspace_state_analyses",
                         "subspace_state_roots"))
        for flag in ("baseline_state_analyses", "preparation_state_analyses", "statistical_and_sampling_figures", "subspace_state_analyses"):
            if not isinstance(d.get(flag, False), bool):
                raise ConfigError(f"diagnostics.{flag} must be true or false")
        roots = d.get("subspace_state_roots", [])
        if not isinstance(roots, list) or not all(isinstance(r, str) for r in roots):
            raise ConfigError("diagnostics.subspace_state_roots must be a list of repo-relative directories")
        for root in roots:
            _existing(root, "diagnostics.subspace_state_roots")
        dims = d.get("dmrg_bond_dims", [])
        if not isinstance(dims, list) or any(isinstance(v, bool) or not isinstance(v, int) or v < 2 for v in dims):
            raise ConfigError("diagnostics.dmrg_bond_dims must be a list of bond dimensions (integers >= 2)")
    if "rounds_decided_during_the_run" in top:
        # runs whose rounds and shots per round are decided during the run (sqdlab.rounds_decided_during_the_run): one figure group per entry
        r = _check_keys(top["rounds_decided_during_the_run"], "rounds_decided_during_the_run", (), ("figure", "arms", "decision", "factor",
                                                                                                    "design", "trajectory", "surface",
                                                                                                    "error_bound_lines", "allocation_scorers_drawn",
                                                                                                    "benchmark_curves", "every_setting_table",
                                                                                                    "configurations_figures", "benchmark_curves_drawn",
                                                                                                    "setting_diagnostics", "benchmark_curves_smallest_shots",
                                                                                                    "benchmark_after_every_round"))
        # error_bound_lines: the epsilon_2 figures draw the bound's lines (sqdlab.error_bound_runs, every run's own estimate, cached per run)
        # instead of sqrt(epsilon_2) (owner, 2026-11-23); off by default, the per-run computation is not free
        if not isinstance(r.get("error_bound_lines", False), bool):
            raise ConfigError("rounds_decided_during_the_run.error_bound_lines must be true or false")
        # benchmark_curves (owner, 2026-11-25): the baselines the configurations figures draw beside HCI, and each run's error over theirs
        # (sqdlab.benchmark_curves), a baseline -> "ucj_variants" (the report's declared UCJ-SQD curve) or a table of baseline runs (a
        # repository-relative path; it need not exist yet: a baseline without data is not drawn); none when absent
        from .benchmark_curves import FROM_THE_REPORT, NAMES
        curves = r.get("benchmark_curves", {})
        if not isinstance(curves, Mapping) or any(b not in NAMES or not isinstance(s, str) or not s for b, s in curves.items()):
            raise ConfigError(f"rounds_decided_during_the_run.benchmark_curves: a baseline ({', '.join(NAMES)}) -> \"{FROM_THE_REPORT}\" or "
                              "the path of a table of baseline runs")
        if any(s == FROM_THE_REPORT and b != "ucj_sqd" for b, s in curves.items()):
            raise ConfigError(f"rounds_decided_during_the_run.benchmark_curves: only ucj_sqd comes from \"{FROM_THE_REPORT}\"")
        if "ucj_sqd" in curves and not top.get("benchmark", {}).get("ucj", {}).get("curve", {}).get("reps"):
            raise ConfigError("rounds_decided_during_the_run.benchmark_curves.ucj_sqd: [benchmark.ucj.curve] reps names the declared curve")
        # benchmark_curves_drawn (2026-11-25): the declared benchmark curves the configurations figures draw; every declared one when absent
        drawn_curves = r.get("benchmark_curves_drawn", list(curves))
        if not isinstance(drawn_curves, list) or set(drawn_curves) - set(curves):
            raise ConfigError("rounds_decided_during_the_run.benchmark_curves_drawn: a list of declared benchmark curves")
        # benchmark_curves_smallest_shots (owner, 2026-11-25: the 1e2-shot UCJ-SQD point removed): a declared curve -> the smallest shot
        # budget its figures and ratios keep; every budget when absent
        smallest = r.get("benchmark_curves_smallest_shots", {})
        if not isinstance(smallest, Mapping) or set(smallest) - set(curves) or any(
                isinstance(v, bool) or not isinstance(v, (int, float)) or v <= 0 for v in smallest.values()):
            raise ConfigError("rounds_decided_during_the_run.benchmark_curves_smallest_shots: a declared benchmark curve -> a positive shot count")
        # every_setting_table (2026-11-25): one table of every setting without a score floor, csv/factorial_every_setting.csv; off when absent
        if not isinstance(r.get("every_setting_table", False), bool):
            raise ConfigError("rounds_decided_during_the_run.every_setting_table must be true or false")
        # configurations_figures (owner, 2026-11-25: the epsilon_1 labels of the 15-panel N2 figure could not be read; "more figures, not
        # more panels"): "one_figure_per_system" draws a figure per system with the epsilon_1 labels by their power of ten; absent: one figure
        if r.get("configurations_figures", "one_figure") not in ("one_figure", "one_figure_per_system"):
            raise ConfigError("rounds_decided_during_the_run.configurations_figures must be \"one_figure\" or \"one_figure_per_system\"")
        # allocation_scorers_drawn: the shot allocation scorers the figures draw (owner, 2026-11-23: the squared residual norm, a score in
        # Ha^2, is not drawn); every scorer when absent; the tables keep every scorer
        drawn = r.get("allocation_scorers_drawn", [])
        if not isinstance(drawn, list) or not all(isinstance(s, str) for s in drawn):
            raise ConfigError("rounds_decided_during_the_run.allocation_scorers_drawn must be a list of scorer names (e.g. en_noamp)")
        # arms: a name -> the experiment and the run-column values that select one cell of it (the declared arms of the first runs);
        # decisions: one figure each, comparing arms (paired: series of arms over the same levels; trade_off: curves of arms) or the
        # levels of a declared factor (factor: a factorial grid, its factors and sub-designs declared here)
        factor_names = set()
        for i, factor in enumerate(r.get("factor", [])):
            where = f"rounds_decided_during_the_run.factor[{i}]"
            # square_root_unit: the unit of the level's square root, written beside the level (epsilon_2 in Ha^2 with its square root in Ha)
            # extension_levels: levels only some runs of a design have (its extension_experiments; owner, 2026-11-24: exact PT at three larger
            # epsilon_1 and two larger admission thresholds), kept out of everything that reads the complete factorial
            f = _check_keys(factor, where, ("name", "column", "label", "unit", "levels", "reference"),
                            ("values", "rank_by_least_work", "square_root_unit", "extension_levels", "symbol_names_the_square_root"))
            # symbol_names_the_square_root (owner, 2026-11-25: "just epsilon2 now"): the label's symbol names the level's square root, in
            # square_root_unit (epsilon_2 written in Ha on the residual norm); off when absent (the square root written beside the symbol)
            if not isinstance(f.get("symbol_names_the_square_root", False), bool) or (f.get("symbol_names_the_square_root") and not f.get("square_root_unit")):
                raise ConfigError(f"{where}.symbol_names_the_square_root must be true or false, and true only with square_root_unit")
            # the factor's name becomes a column of the run table (sqdlab.rounds_decided_during_the_run.factorial_runs) beside the run columns
            if not re.fullmatch(r"[a-z0-9_]+", str(f["name"])) or f["name"] in _RUN_COLUMNS or f["name"] in factor_names:
                raise ConfigError(f"{where}.name: lowercase letters, digits and underscores, unique, and no run column's name")
            _check_columns([f["column"]], _RUN_COLUMNS, where)
            if not isinstance(f["levels"], list) or len(f["levels"]) < 2 or f["reference"] not in f["levels"]:
                raise ConfigError(f"{where}: at least two levels, the reference among them")
            if len(f.get("rank_by_least_work", f["levels"])) != len(f["levels"]):
                raise ConfigError(f"{where}.rank_by_least_work: one rank per level (0: the least work or new formalism, plan 3.5)")
            if "values" in f and any(len(v) != len(f["levels"]) for v in f["values"].values()):
                raise ConfigError(f"{where}.values: one value per level for each allocation scorer")
            extension = f.get("extension_levels", [])
            if not isinstance(extension, list) or (extension and "values" in f) or any(
                    isinstance(v, bool) or not isinstance(v, (int, float)) or v in f["levels"] for v in extension):
                raise ConfigError(f"{where}.extension_levels: numbers that are not among the levels (not for a factor declared by `values`)")
            factor_names.add(f["name"])
        for i, design in enumerate(r.get("design", [])):
            where = f"rounds_decided_during_the_run.design[{i}]"
            # extension_experiments: experiments whose every run is at an extension level of one of the design's factors (the others as declared)
            d = _check_keys(design, where, ("name", "experiment", "factors"), ("extension_experiments",))
            if d["experiment"] not in (conditions or set()) or not d["factors"] or set(d["factors"]) - factor_names:
                raise ConfigError(f"{where}: a declared experiment and the declared factors that vary in it "
                                  f"(unknown: {sorted(set(d['factors']) - factor_names)})")
            extension = d.get("extension_experiments", [])
            if not isinstance(extension, list) or set(extension) - (conditions or set()) or d["experiment"] in extension:
                raise ConfigError(f"{where}.extension_experiments: declared experiments other than the design's own")
        arms = r.get("arms", {})
        for name, arm in arms.items():
            where = f"rounds_decided_during_the_run.arms.{name}"
            if not isinstance(arm, Mapping) or arm.get("experiment") not in (conditions or set()):
                raise ConfigError(f"{where}: give the `experiment` (a declared experiment) and the run-column values of the arm")
            _check_columns([k for k in arm if k != "experiment"], _RUN_COLUMNS | tags, where)
        design_factors = {d["name"]: set(d["factors"]) for d in r.get("design", [])}
        for i, decision in enumerate(r.get("decision", [])):
            where = f"rounds_decided_during_the_run.decision[{i}]"
            if decision.get("kind") == "factor":
                # the levels of one factor in every design that varies it; split_by: factors within whose levels the effect is also read
                d = _check_keys(decision, where, ("name", "title", "kind", "factor"), ("split_by",))
                if not re.fullmatch(r"[a-z0-9_]+", str(d["name"])) or d["factor"] not in factor_names or set(d.get("split_by", [])) - factor_names:
                    raise ConfigError(f"{where}: name in lowercase letters, digits and underscores; factor and split_by among the declared factors")
                continue
            if decision.get("kind") == "policy":
                # two designs that differ in their shot policy (no shared b): each_level_of, a factor of the second design compared level by
                # level (the score floor); rank_by_least_work, per design (the owner's step 3)
                d = _check_keys(decision, where, ("name", "title", "kind", "designs"), ("each_level_of", "rank_by_least_work"))
                pair = d["designs"]
                if (not re.fullmatch(r"[a-z0-9_]+", str(d["name"])) or not isinstance(pair, list) or len(pair) != 2
                        or set(pair) - set(design_factors) or len(d.get("rank_by_least_work", [0, 0])) != 2
                        or ("each_level_of" in d and d["each_level_of"] not in design_factors.get(pair[-1], set()))):
                    raise ConfigError(f"{where}: name in lowercase letters, digits and underscores; two declared designs, one rank each, and "
                                      "each_level_of a factor of the second")
                continue
            # same_samples: also read whether every two arms of a series sampled the same determinants (D2, from the sampled-determinant files)
            d = _check_keys(decision, where, ("name", "title", "kind", "series"), ("levels", "same_samples"))
            if not re.fullmatch(r"[a-z0-9_]+", str(d["name"])) or d["kind"] not in ("paired", "trade_off"):
                raise ConfigError(f"{where}: name in lowercase letters, digits and underscores; kind 'paired', 'trade_off', 'factor' or 'policy'")
            for j, series in enumerate(d["series"]):
                sr = _check_keys(series, f"{where}.series[{j}]", ("label", "arms"), ())
                if not sr["arms"] or set(sr["arms"]) - set(arms):
                    raise ConfigError(f"{where}.series[{j}].arms: unknown or empty {sorted(set(sr['arms']) - set(arms))}")
                if d["kind"] == "paired" and len(sr["arms"]) != len(d.get("levels", [])):
                    raise ConfigError(f"{where}.series[{j}]: a paired decision gives one arm per level ({d.get('levels', [])})")
        for i, group in enumerate(r.get("figure", [])):
            where = f"rounds_decided_during_the_run.figure[{i}]"
            g = _check_keys(group, where, ("name", "title", "experiments"), ())
            if not re.fullmatch(r"[a-z0-9_]+", str(g["name"])):
                raise ConfigError(f"{where}.name must be lowercase letters, digits and underscores (it names the figure files)")
            unknown = sorted(set(g["experiments"]) - (conditions or set()))
            if not g["experiments"] or unknown:
                raise ConfigError(f"{where}.experiments: unknown or empty {unknown}; they name declared experiments")
        declared_factors = {f["name"]: f for f in r.get("factor", [])}
        for i, group in enumerate(r.get("trajectory", [])):
            # the error of each round's solve against the shots drawn so far, a curve per b and allocation scorer (owner, 2026-11-21); in a
            # grid, held: a level for each other declared factor; stops_marked: epsilon_1, whose larger levels' runs replay the smallest one's
            # rounds and stop earlier
            where = f"rounds_decided_during_the_run.trajectory[{i}]"
            t = _check_keys(group, where, ("name", "title", "experiments"), ("held", "stops_marked"))
            if not re.fullmatch(r"[a-z0-9_]+", str(t["name"])):
                raise ConfigError(f"{where}.name must be lowercase letters, digits and underscores (it names the figure files)")
            unknown = sorted(set(t["experiments"]) - (conditions or set()))
            if not t["experiments"] or unknown:
                raise ConfigError(f"{where}.experiments: unknown or empty {unknown}; they name declared experiments")
            held = t.get("held", {})
            if not isinstance(held, Mapping) or any(n not in declared_factors or v not in declared_factors[n]["levels"] for n, v in held.items()):
                raise ConfigError(f"{where}.held: each a declared factor and one of its levels")
            if "stops_marked" in t and (t["stops_marked"] not in declared_factors
                                        or declared_factors[t["stops_marked"]]["column"] != "rounds_policy_energy_lowering_threshold"):
                raise ConfigError(f"{where}.stops_marked: the declared factor of epsilon_1 (rounds_policy_energy_lowering_threshold)")
        designs_by_name = {d["name"]: d for d in r.get("design", [])}
        for i, group in enumerate(r.get("surface", [])):
            # the error after rotation over b, epsilon_1 and epsilon_2 of one design (owner, 2026-11-23); held: a level for every other
            # factor of the design, so that each cell is one configuration's seeds
            where = f"rounds_decided_during_the_run.surface[{i}]"
            g = _check_keys(group, where, ("name", "title", "design"), ("held",))
            if not re.fullmatch(r"[a-z0-9_]+", str(g["name"])):
                raise ConfigError(f"{where}.name must be lowercase letters, digits and underscores (it names the figure files)")
            design = designs_by_name.get(g["design"])
            columns = {declared_factors[f]["column"] for f in design["factors"]} if design else set()
            if not {"shots_per_round_policy_fixed_shots", "rounds_policy_energy_lowering_threshold", "sector_admission_threshold"} <= columns:
                raise ConfigError(f"{where}.design: a declared design that varies b, epsilon_1 and epsilon_2")
            others = {f for f in design["factors"] if declared_factors[f]["column"] not in (
                "shots_per_round_policy_fixed_shots", "rounds_policy_energy_lowering_threshold", "sector_admission_threshold")}
            held = g.get("held", {})
            if (not isinstance(held, Mapping) or set(held) != others
                    or any(v not in declared_factors[n]["levels"] for n, v in held.items())):
                raise ConfigError(f"{where}.held: one level for each other factor of the design ({sorted(others)})")
        for i, group in enumerate(r.get("setting_diagnostics", [])):
            # the diagnostics of one setting (owner, 2026-11-25; sqdlab.setting_diagnostics): held, one level (declared or extension) for
            # every factor of the design; remaining_exact_weight, the FCI weight per state the runs never diagonalized (off unless true)
            where = f"rounds_decided_during_the_run.setting_diagnostics[{i}]"
            g = _check_keys(group, where, ("name", "title", "design", "held"), ("remaining_exact_weight", "remaining_exact_weight_per_round"))
            if not re.fullmatch(r"[a-z0-9_]+", str(g["name"])):
                raise ConfigError(f"{where}.name must be lowercase letters, digits and underscores (it names the figure files)")
            design = designs_by_name.get(g["design"])
            held = g.get("held", {})
            if design is None or not isinstance(held, Mapping) or set(held) != set(design["factors"]) or any(
                    v not in [*declared_factors[n]["levels"], *declared_factors[n].get("extension_levels", [])] for n, v in held.items()):
                raise ConfigError(f"{where}: a declared design and, in held, one level (declared or extension) for each of its factors")
            if not isinstance(g.get("remaining_exact_weight", False), bool):
                raise ConfigError(f"{where}.remaining_exact_weight must be true or false")
            # remaining_exact_weight_per_round (owner, 2026-11-25): the same weight after every round, from the runs' round_psi0 exports,
            # drawn as "points" (per state and round, the mean over the seeds with one-SD bars) or as a "heat_map" (state against round,
            # the mean share of the state's weight still missing); off when absent
            per_round = g.get("remaining_exact_weight_per_round")
            if per_round is not None and (per_round not in ("points", "heat_map") or not g.get("remaining_exact_weight", False)):
                raise ConfigError(f'{where}.remaining_exact_weight_per_round must be "points" or "heat_map", and only with remaining_exact_weight')
        names = set()
        for i, block in enumerate(r.get("benchmark_after_every_round", [])):
            # a benchmark figure with a QSENSE point after every round (owner, 2026-11-25; sqdlab.benchmark_after_every_round): one setting
            # of a design (held: one level, declared or extension, for every factor but its b), the b levels drawn, a curve each, and the
            # benchmark curves it draws (its own list: the configurations figures keep benchmark_curves_drawn); a listed baseline without
            # data (not declared in benchmark_curves, or no rows yet) is not drawn and the caption says so
            where = f"rounds_decided_during_the_run.benchmark_after_every_round[{i}]"
            g = _check_keys(block, where, ("name", "title", "design", "held", "b_levels", "benchmark_curves"))
            if not re.fullmatch(r"[a-z0-9_]+", str(g["name"])) or g["name"] in names:
                raise ConfigError(f"{where}.name must be lowercase letters, digits and underscores (it names the figure files), one per block")
            names.add(g["name"])
            design = designs_by_name.get(g["design"])
            b = next((f for f in design["factors"] if declared_factors[f]["column"] == "shots_per_round_policy_fixed_shots"), None) if design else None
            held = g.get("held", {})
            if design is None or b is None or not isinstance(held, Mapping) or set(held) != set(design["factors"]) - {b} or any(
                    v not in [*declared_factors[n]["levels"], *declared_factors[n].get("extension_levels", [])] for n, v in held.items()):
                raise ConfigError(f"{where}: a declared design with a b factor and, in held, one level (declared or extension) for each of its "
                                  "other factors")
            levels = [*declared_factors[b]["levels"], *declared_factors[b].get("extension_levels", [])]
            if not isinstance(g["b_levels"], list) or not g["b_levels"] or len(set(g["b_levels"])) != len(g["b_levels"]) or any(
                    v not in levels for v in g["b_levels"]):
                raise ConfigError(f"{where}.b_levels: a list of distinct levels of {b} ({levels})")
            listed = g["benchmark_curves"]
            if not isinstance(listed, list) or len(set(map(str, listed))) != len(listed) or any(c not in NAMES for c in listed):
                raise ConfigError(f"{where}.benchmark_curves: a list of distinct baselines ({', '.join(NAMES)})")
    if "power" in top:
        p = _check_keys(top["power"], "power", ("filter",), ("pp_rot", "levels"))
        _check_columns(p["filter"], _RUN_COLUMNS, "power.filter")
        if not p.get("pp_rot", ["none"]) or not all(isinstance(v, str) for v in p.get("pp_rot", [])):
            raise ConfigError("power.pp_rot must be a list of rotation names, most preferred first")
        levels = _check_keys(p.get("levels", dict.fromkeys(POWER_FACTORS, 1)), "power.levels", POWER_FACTORS)
        if any(not isinstance(v, int) or v < 1 for v in levels.values()):
            raise ConfigError("power.levels must give the number of levels (>= 1) of each crossed factor")


def _parse_exclude(value: Any) -> tuple[str, ...]:
    if isinstance(value, str) or not all(isinstance(v, str) and v for v in value):
        raise ConfigError("study.exclude_dirs must be a list of non-empty strings")
    return tuple(value)


def load_study(path: str | Path) -> Study:
    path = Path(path)
    with path.open("rb") as fh:
        raw = tomllib.load(fh)
    top = _check_keys(raw, path.name, ("study", "systems"), ("experiment", "labels") + ANALYSIS_SECTIONS)
    s = _check_keys(top["study"], "study", ("name", "label"),
                    ("chem_acc_ha", "min_shots", "timezone", "output_dir", "exclude_dirs", "stage_outputs",
                     "export_subspace_ground_states", "sweep_root", "name_knobs", "fixed_conditions", "held_fixed",
                     "fixed_conditions_in_caption"))
    if not isinstance(s.get("fixed_conditions_in_caption", False), bool):
        raise ConfigError("study.fixed_conditions_in_caption must be true or false")
    if not isinstance(s.get("held_fixed", {}), dict) or set(s.get("held_fixed", {})) - set(KNOBS):
        raise ConfigError(f"study.held_fixed must map registry knobs to one value each, e.g. {{ rounds = 3, window = 1 }}; known {sorted(KNOBS)}")
    unknown = sorted(set(s.get("name_knobs", ())) - set(KNOBS))
    if unknown:
        raise ConfigError(f"study.name_knobs: unknown knob(s) {unknown}; known {sorted(KNOBS)}")

    systems = {name: _parse_system(name, sraw) for name, sraw in top["systems"].items()}
    seen: dict[str, str] = {}
    for system in systems.values():
        for frame, fpaths in system.frames.items():
            for fpath in fpaths:
                if fpath in seen:
                    raise ConfigError(f"FCIDUMP {fpath} is listed twice ({seen[fpath]} and {system.name}.{frame})")
                seen[fpath] = f"{system.name}.{frame}"

    default_resources = _parse_resources({}, "resources")
    experiments: dict[str, Experiment] = {}
    dirs: dict[str, str] = {}
    for i, eraw in enumerate(top.get("experiment", [])):
        where = f"experiment[{i}]"
        exp = (_parse_legacy(eraw, where, systems, default_resources) if "dir" in eraw
               else _parse_generated(eraw, where, s, systems))
        if exp.name in experiments or exp.path in dirs:
            raise ConfigError(f"{where}: experiment {exp.name!r} ({exp.path}) is declared twice; give one of them "
                              "another knob value or a `suffix`")
        experiments[exp.name] = exp
        dirs[exp.path] = exp.name
    _check_analysis(top, {frame for system in systems.values() for frame in system.frames},
                    {tag for exp in experiments.values() for tag in exp.tags}, set(experiments), declared_angle_sources(experiments))
    study = Study(
        name=s["name"], label=s["label"], source=path.resolve(),
        chem_acc_ha=float(s.get("chem_acc_ha", DEFAULT_CHEM_ACC_HA)), min_shots=int(s.get("min_shots", 0)),
        timezone=ZoneInfo(s.get("timezone", DEFAULT_TIMEZONE)),
        output_dir=REPO_ROOT / s.get("output_dir", f"results/{s['name']}"),
        sweep_root=repo_relative(s["sweep_root"]) if s.get("sweep_root") else None,
        exclude_dirs=_parse_exclude(s.get("exclude_dirs", DEFAULT_EXCLUDE)),
        systems=_frozen(systems), experiments=_frozen(experiments), labels=_frozen(top.get("labels", {})),
        sections=_frozen({k: top[k] for k in ANALYSIS_SECTIONS if k in top}),
        fixed_conditions=tuple(str(line) for line in s.get("fixed_conditions", ())),
        fixed_conditions_in_caption=bool(s.get("fixed_conditions_in_caption", False)),
        held_fixed=_frozen(dict(s.get("held_fixed", {}))),
    )
    named = study.sections.get("benchmark", {}).get("qsense", {}).get("experiment")
    for name in ([] if named is None else [named] if isinstance(named, str) else named):      # one experiment name, or a list of them
        study.experiment(name)     # ConfigError unless it names exactly one experiment
    return study
