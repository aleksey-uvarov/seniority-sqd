"""Single source of truth for sweep knobs and adaptive-sampling methods.

A quantity a sweep can vary has three names in this repo: its canonical runs-table
column, its key in a JSONL record's ``config`` (``Knob.config_key``), and its
``experiments/parameter_sweep_naive_grid_search.py`` flag (``Knob.flag``). A :class:`Knob`
binds them, with the value older records that predate the key must be read as. Loading
(:func:`normalize_config`), config validation (:meth:`Knob.check`) and sweep orchestration
(:func:`driver_args`) all read :data:`KNOBS`. A knob that main.py also encodes in its
round-file names declares a :class:`Stem` and needs its group in ``layout.ROUND_FILE``.
A knob whose main.py option is gone stays here read-only (``Knob.legacy``): its column, reader and
file token keep stored records and round files loading; one that stored study files still declare
is ``Knob.declared_by_stored_studies``, which loads and cannot be sampled again (its stored
samples can still be post-processed).
The history of result-changing commits lives in ``legacy/history.py``.
"""
from __future__ import annotations

import json
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from enum import Enum
from fractions import Fraction
from itertools import product
from pathlib import Path
from typing import Any, Literal

import numpy as np

from adaptive_round_policies import (DEFAULT_ROUNDS_POLICY, DEFAULT_SHOTS_PER_ROUND_POLICY, ROUNDS_POLICIES,
                                     SHOTS_PER_ROUND_POLICIES)
from en_csf_angle_options import (DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE, DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE,
                                  DEFAULT_EN_CSF_ANGLE_REFERENCE, EN_CSF_ANGLE_CAP_MAGNITUDES, EN_CSF_ANGLE_CAP_RULES,
                                  EN_CSF_ANGLE_DONOR_SOURCES, EN_CSF_ANGLE_REFERENCES, current_en_csf_angle_cap_magnitude,
                                  current_en_csf_angle_donor_source, current_en_csf_angle_reference,
                                  recorded_en_csf_angle_cap)

Config = Mapping[str, Any]
Row = Mapping[str, Any]
Stage = Literal["sampling", "processing"]              # when a knob acts
RecordKind = Literal["sample", "pp", "full"]            # which driver pass wrote a record
Call = Literal["sample_only", "full", "processing"]     # which driver pass to launch
KnobValues = Mapping[str, Sequence[Any]]
DEFAULT_SOLVER_TOL_HA = 1e-8       # main.py's eigensolver tolerance when a run records none (--eigensolver-tol)


class SchemaError(ValueError):
    """A record or sweep value that the registry cannot interpret."""


# ── methods ─────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class Method:
    key: str
    label: str
    family: Literal["baseline", "oracle", "bandit", "adaptive_uniform"]
    amp_access: bool = False          # reads --explicit-access-to-qsense-amplitudes
    gauge_sensitive: bool = False     # scores through the Helm/pyci coupling phase (legacy/history.py)

    @property
    def adaptive(self) -> bool:
        return self.family != "baseline"


METHODS: dict[str, Method] = {m.key: m for m in (
    Method("uniform", "Uniform shot allocation", "baseline"),
    Method("en", "Exact PT", "oracle", amp_access=True, gauge_sensitive=True),
    Method("residual_norm", "Residual norm", "oracle", amp_access=True),
    # the square root of residual_norm's score (main.py, 2026-11-19): the same order of the states, other shares of a round
    Method("residual_norm_not_squared", "Residual norm, not squared", "oracle", amp_access=True),
    Method("en_bandit_loo", "Deflated PT (MLE)", "bandit", gauge_sensitive=True),
    Method("en_bandit_loo_goodturing", "Deflated PT (Good--Turing)", "bandit", gauge_sensitive=True),
    Method("en_bandit_block", "Full-batch leave-out", "bandit"),
    # Constant score: every round spreads its budget evenly over the ACTIVE states (the sector-growth arm without a scorer).
    Method("uniform_sectors", "Uniform over the active states", "adaptive_uniform"),
)}
BASELINE = next(m.key for m in METHODS.values() if not m.adaptive)


def methods_where(predicate: Callable[[Method], bool]) -> frozenset[str]:
    return frozenset(key for key, method in METHODS.items() if predicate(method))


def read_method(cfg: Config) -> str:
    """Canonical method key: the baseline for non-adaptive runs, else the scorer name."""
    if not parse_bool(cfg.get("adaptive_sampling"), missing=False):
        return BASELINE
    scorer = cfg.get("adaptive_sampling_scorer")
    if not scorer:
        raise SchemaError("adaptive_sampling is set but adaptive_sampling_scorer is empty")
    return str(scorer)


# main.py writes these scorers into its file names by a shorter token (main.ADAPTIVE_SAMPLING_SCORER_FILE_TOKENS, kept short for
# the 255-character limit of a file name; test_sqdlab_registry checks the two maps agree); every other scorer by its name
METHOD_OF_SCORER_FILE_TOKEN = {"rootresnorm": "residual_norm_not_squared"}


def method_args(method: str) -> list[str]:
    """Driver flags selecting ``method`` (round history is always exported for adaptive runs)."""
    if method not in METHODS:
        raise SchemaError(f"unknown method {method!r}; known: {sorted(METHODS)}")
    if not METHODS[method].adaptive:
        return ["--adaptive-sampling", "false"]
    return ["--adaptive-sampling", "true", "--adaptive-sampling-scorer", method, "--export-round-history"]


def _method_where(predicate: Callable[[Method], bool]) -> Callable[[Row], bool]:
    keys = methods_where(predicate)
    return lambda row: row["method"] in keys


def _always(_: Row) -> bool:
    return True


def _en_csf(row: Row) -> bool:
    return row.get("angles") == "en-csf"


# ── string-encoded values ───────────────────────────────────────────────────────

NO_ROTATION = "none"
ROTATION_GRADIENTS = frozenset({"fd", "analytical"})


def format_senset(seniorities: Iterable[int]) -> str:
    """Canonical seniority-set label, e.g. ``(10, 6, 8) -> "6-8-10"``."""
    values = sorted({int(s) for s in seniorities})
    if not values:
        raise SchemaError("empty seniority set")
    return "-".join(map(str, values))


def parse_senset(label: str) -> tuple[int, ...]:
    try:
        return tuple(int(s) for s in str(label).split("-"))
    except ValueError as exc:
        raise SchemaError(f"seniority set {label!r} is not like '6-8-10'") from exc


def contiguous_senset(max_seniority: int) -> str:
    """The set ``main.py`` builds from ``--max_seniority``: ``range(0, max + 1, 2)``."""
    return format_senset(range(0, int(max_seniority) + 1, 2))


def is_contiguous(senset: str) -> bool:
    """True when ``senset`` is what ``--max_seniority`` alone would generate."""
    return senset == contiguous_senset(parse_senset(senset)[-1])


def format_space(lo: int, hi: int) -> str:
    return f"{int(lo)}-{int(hi)}"


def parse_space(label: str) -> tuple[int, int]:
    try:
        lo, hi = (int(x) for x in str(label).split("-"))
    except ValueError as exc:
        raise SchemaError(f"orbital window {label!r} is not like '0-9'") from exc
    return lo, hi


def format_pp_rot(gradient: str, max_macro: int) -> str:
    return f"{gradient}_max{int(max_macro)}"


def parse_pp_rot(label: str) -> tuple[str, int]:
    gradient, sep, max_macro = str(label).rpartition("_max")
    if not sep or gradient not in ROTATION_GRADIENTS or not max_macro.isdigit():
        raise SchemaError(f"pp_rot {label!r} is not '{NO_ROTATION}' or '<fd|analytical>_max<N>'")
    return gradient, int(max_macro)


def read_pp_rot(rotate: Any, gradient: Any, max_macro: Any) -> str:
    """Post-sampling rotation label; missing gradient/max-macro fields predate those keys,
    when main.py always ran ``fd`` with one macro-cycle."""
    if not parse_bool(rotate, missing=False):
        return NO_ROTATION
    return format_pp_rot("fd" if _missing(gradient) else str(gradient), 1 if _missing(max_macro) else int(max_macro))


def parse_bool(value: Any, *, missing: bool | None = None) -> bool:
    if _missing(value):
        if missing is None:
            raise SchemaError("missing boolean")
        return missing
    if isinstance(value, str):
        if value.strip().lower() not in ("true", "false"):
            raise SchemaError(f"not a boolean: {value!r}")
        return value.strip().lower() == "true"
    return bool(value)


def parse_int(value: Any) -> int:
    """An integer, accepting integral floats/strings but never truncating or taking booleans."""
    if isinstance(value, bool):
        raise SchemaError(f"not an integer: {value!r}")
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise SchemaError(f"not an integer: {value!r}") from exc
    if not number.is_integer():
        raise SchemaError(f"not an integer: {value!r}")
    return int(number)


def parse_float(value: Any) -> float:
    if isinstance(value, bool):
        raise SchemaError(f"not a number: {value!r}")
    try:
        return float(value)
    except (TypeError, ValueError) as exc:
        raise SchemaError(f"not a number: {value!r}") from exc


def _missing(value: Any) -> bool:
    return value is None or (isinstance(value, float) and np.isnan(value))


def _fmt(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


# ── knobs ───────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class Stem:
    """How main.py writes a knob into its round/allocation file names (``layout.ROUND_FILE``).

    ``group`` is the regex group holding the value; ``flag`` marks a presence-only token and
    gives the knob value when the token is present; ``adaptive_only`` marks tokens that only
    appear inside the adaptive-sampling infix, i.e. are absent for non-adaptive methods.
    """
    group: str
    flag: bool | None = None
    adaptive_only: bool = False
    absent: Any = None                # the knob value when its (value) token is missing: main.py's default writes none


# main.py --ucsf_pair_excitation_order values (ucsf_pair_excitation_orders.UCSF_PAIR_EXCITATION_ORDERS, kept here by name so this
# module does not import the numerical code; test_sqdlab_registry checks the two agree). DEFAULT_PAIR_ORDER is the order of a record
# or a study without one: main.py's default until 2026-11-19 (ucsf_pair_excitation_orders.SELECT_IA_PAIRS_ENERGY_LOOP_ORDER); the
# driver passes it to main.py, whose default is now fermi_level_distance
DEFAULT_PAIR_ORDER = "global_energy_lowering"
PAIR_ORDERS = ("global_energy_lowering", "global_energy_lowering_from_secular_equation", "two_state_lowering_vs_pool_ground_state",
               "diagonal_energy_gap", "two_state_lowering_vs_own_csf", "fermi_level_distance", "uniform_random",
               "two_state_lowering_vs_angle_reference", "three_state_lowering_vs_own_csf_and_angle_reference")


class Default(Enum):
    REQUIRED = "required"   # the sweep must set the knob
    OMIT = "omit"           # leave the flag off: the driver's own default is the intended value


@dataclass(frozen=True)
class Knob:
    """One sweep dimension.

    ``read`` maps a raw record ``config`` to the canonical value; it runs only when
    ``applies(row)`` holds for the row read so far, so a knob may depend only on knobs
    declared before it (``depends_on``, checked at import). ``encode`` maps a checked list
    of canonical values to driver argv; ``None`` marks a read-only knob. ``default`` is what
    sweeps get when they leave the knob unset: never the driver's own defaults, several of
    which differ from every production launcher. ``pp_forward`` says whether the
    post-processing (``--from-samples``) driver call passes the flag; the others ride along
    from the sample-only records. ``stem`` says how main.py puts the value in its round and
    allocation file names; only such knobs may take several values in one driver call, since
    its parallel workers would otherwise overwrite each other's files.
    """
    name: str
    label: str
    read: Callable[[Config], Any]
    encode: Callable[[Sequence[Any]], list[str]] | None
    stage: Stage = "sampling"
    applies: Callable[[Row], bool] = _always
    depends_on: tuple[str, ...] = ()
    default: tuple[Any, ...] | Default = Default.REQUIRED
    listable: bool = True
    choices: frozenset[Any] | None = None
    canonical: Callable[[Any], Any] = lambda value: value
    pp_forward: bool = True
    stem: Stem | None = None
    config_key: str | None = None
    flag: str | None = None
    token: str = ""                   # experiment-name token (default: name without underscores)
    ucsf_key: bool = False            # feeds the csf_ucsf_cache UCSF key (sqdlab.sweep warm-up)
    legacy: bool = False              # read-only, kept so old records and round-file tokens still load
    # A legacy knob that the study files of stored runs declare (main.py lost its option on 2026-11-18): a declaration is
    # checked and loads, so those experiments keep their names, groups and reports; no sampling call can be made with it
    # (driver_args), so they cannot be run again. Their stored samples can still be post-processed.
    declared_by_stored_studies: bool = False

    def name_token(self, value: Any) -> str:
        """``value`` as an experiment-name fragment: ``csf0-9``, ``angles-en-csf``, ``enrich``/``noenrich``."""
        token = self.token or self.name.replace("_", "")
        if isinstance(value, bool):
            return token if value else f"no{token}"
        text = Path(value).stem if self.name == "orbene_file" else _fmt(value).replace("/", "-")
        return f"{token}{text}" if text[:1].isdigit() else f"{token}-{text}"

    def check(self, values: Sequence[Any]) -> list[Any]:
        """Canonical form of a sweep's value list, validated; raises SchemaError."""
        if self.encode is None and not self.declared_by_stored_studies:
            raise SchemaError(f"knob {self.name!r} is " + ("a legacy knob, read-only" if self.legacy else "read-only")
                              + "; sweeps cannot set it")
        if not values:
            raise SchemaError(f"knob {self.name!r} has an empty value list")
        if not self.listable and len(values) != 1:
            raise SchemaError(f"knob {self.name!r} takes exactly one value per sweep cell, got {list(values)}")
        try:
            canon = [self.canonical(v) for v in values]
        except (TypeError, ValueError) as exc:
            if isinstance(exc, SchemaError):
                raise
            raise SchemaError(f"knob {self.name!r}: {exc}") from exc
        if self.choices is not None:
            bad = [v for v in canon if v not in self.choices]
            if bad:
                raise SchemaError(f"knob {self.name!r}: {bad} not among {sorted(map(str, self.choices))}")
        return canon

    def argv(self, values: Sequence[Any]) -> list[str]:
        assert self.encode is not None
        return self.encode(self.check(values))

    def defaults(self) -> list[Any]:
        return [] if isinstance(self.default, Default) else list(self.default)


def _simple(name: str, key: str, flag: str, *, cast: Callable[[Any], Any], label: str,
            missing: Any = None, **options: Any) -> Knob:
    def read(cfg: Config) -> Any:
        value = cfg.get(key)
        return missing if value is None else cast(value)

    def encode(values: Sequence[Any]) -> list[str]:
        return [flag, ",".join(_fmt(v) for v in values)]

    return Knob(name=name, label=label, read=read, encode=encode, canonical=cast, config_key=key, flag=flag,
                **options)


def _single(encode_one: Callable[[Any], list[str]]) -> Callable[[Sequence[Any]], list[str]]:
    """Encoder for a single-valued knob (``Knob.check`` has enforced ``len == 1``)."""
    def encode(values: Sequence[Any]) -> list[str]:
        (value,) = values
        return encode_one(value)
    return encode


def _read_senset(cfg: Config) -> str:
    if cfg.get("seniorities"):
        return format_senset(cfg["seniorities"])
    if cfg.get("max_seniority") is None:
        raise SchemaError("record has neither seniorities nor max_seniority")
    return contiguous_senset(cfg["max_seniority"])


def _encode_senset(senset: str) -> list[str]:
    if is_contiguous(senset):
        return ["--max-seniority", str(parse_senset(senset)[-1])]
    return ["--seniorities-sets", json.dumps([list(parse_senset(senset))])]


def _canonical_space(value: Any) -> str:
    return format_space(*parse_space(value))


def _read_space(lo_key: str, hi_key: str) -> Callable[[Config], str]:
    return lambda cfg: format_space(cfg[lo_key], cfg[hi_key])


def _encode_ucsf_space(space: str) -> list[str]:
    lo, hi = parse_space(space)
    return ["--lowest-mo-ucsf", str(lo), "--highest-mo-ucsf", str(hi)]


def _canonical_theta_ref(value: Any) -> str:
    value = str(value)
    if value in ("hf", "max"):
        return value
    if not value.isdigit() or int(value) % 2:
        raise SchemaError(f"theta_ref {value!r} is not 'hf', 'max' or an even seniority")
    return str(int(value))


def _read_theta_ref(cfg: Config) -> str:
    if parse_bool(cfg.get("theta_ref_hf"), missing=False):
        return "hf"
    sen = cfg.get("theta_ref_seniority")
    return "max" if sen is None else str(int(sen))


def _encode_theta_ref(value: str) -> list[str]:
    if value == "hf":
        return ["--theta-ref-hf", "true"]
    if value == "max":
        return []
    return ["--theta-ref-seniority", value]


def _canonical_pp_rot(value: Any) -> str:
    value = str(value)
    if value != NO_ROTATION:
        parse_pp_rot(value)
    return value


def _encode_pp_rot(values: Sequence[Any]) -> list[str]:
    rotated = [parse_pp_rot(v) for v in values if v != NO_ROTATION]
    rotate = (["false"] if NO_ROTATION in values else []) + (["true"] if rotated else [])
    argv = ["--rotate-orbitals", ",".join(rotate)]
    if rotated:
        gradients = sorted({g for g, _ in rotated})
        max_macros = sorted({m for _, m in rotated})
        if set(rotated) != set(product(gradients, max_macros)):
            raise SchemaError(f"pp_rot {list(values)} is not a full gradient x max_macro product; "
                              "the driver crosses the two lists, so split it into separate sweeps")
        argv += ["--rotation-gradient-method", ",".join(gradients),
                 "--rotation-max-macro", ",".join(map(str, max_macros))]
    return argv


def _repo_path(value: Any) -> str:
    from .layout import repo_relative     # layout imports this module

    return repo_relative(str(value))


def _read_orbene_file(cfg: Config) -> str | None:
    return _repo_path(cfg["orbene_input"]) if cfg.get("orbene_input") else None


# main.py writes the admission scorer into its file names as the note's symbol (utils_sample_reallocation_optimized.
# SECTOR_ADMISSION_FILE_TOKENS; test_sector_admission checks the two maps agree).
SECTOR_ADMISSION_SCORER_OF_FILE_TOKEN = {"Dres": "support_residual_norm", "rootDres": "support_residual_norm_not_squared",
                                        "D2state": "two_state_energy_lowering"}


def _sector_admission_scorer_name(value: Any) -> str:
    return SECTOR_ADMISSION_SCORER_OF_FILE_TOKEN.get(str(value), str(value))


# main.py --rounds_policy and --shots_per_round_policy (adaptive_round_policies, 2026-11-19), by name or by their file token (`_roundsdE`,
# `_shotsbmin` / `_shotsbmax` / `_shotsbtop`). The default policies (a fixed number of rounds, the total shots split evenly over them) read as None: they
# are what every record without the options ran, and their file names carry no token.
ROUNDS_POLICY_OF_FILE_TOKEN = {p.file_token: name for name, p in ROUNDS_POLICIES.items() if p.file_token}
SHOTS_PER_ROUND_POLICY_OF_FILE_TOKEN = {p.file_token: name for name, p in SHOTS_PER_ROUND_POLICIES.items() if p.file_token}


def _policy_name(of_token: Mapping[str, str], default: str) -> Callable[[Any], str | None]:
    def cast(value: Any) -> str | None:
        name = of_token.get(str(value), str(value))
        return None if name == default else name
    return cast


_rounds_policy_name = _policy_name(ROUNDS_POLICY_OF_FILE_TOKEN, DEFAULT_ROUNDS_POLICY)
_shots_per_round_policy_name = _policy_name(SHOTS_PER_ROUND_POLICY_OF_FILE_TOKEN, DEFAULT_SHOTS_PER_ROUND_POLICY)


def ends_by_a_threshold(row: Row) -> bool:
    """A run of --rounds_policy until_energy_lowering_below_threshold: it has no --shots and no --adaptive_n_rounds; it ends by itself and
    each round's shots come from the round's scores (--shots_per_round_policy), so its shots and rounds are outcomes (load:
    shots_used, rounds_used), not knobs."""
    return row.get("rounds_policy") is not None


def _en_csf_angle_option(current: Callable[[Any], str]) -> Callable[[Any], str]:
    """en_csf_angle_options' mapping of a recorded value (current, legacy, or a file token) to the current one, as a
    SchemaError on an unknown value. Declared values must be current ones (config.py checks them before this)."""
    def cast(value: Any) -> str:
        try:
            return current(value)
        except ValueError as exc:
            raise SchemaError(str(exc)) from exc
    return cast


def _read_en_csf_angle_cap(cfg: Config) -> str:
    """The pi/4 cap rule an en-csf record was made under (en_csf_angle_options.recorded_en_csf_angle_cap)."""
    try:
        return recorded_en_csf_angle_cap(cfg.get("en_csf_angle_cap"), cfg.get("en_csf_angle_reference"))
    except ValueError as exc:
        raise SchemaError(str(exc)) from exc


def _canonical_uniform_frac(value: Any) -> str:
    """first_round_uniform_frac as typed (``0.25``, ``1/3``); the round-file token writes ``/`` as ``-``."""
    text = str(value).strip().replace("-", "/")
    try:
        frac = Fraction(text)
    except ValueError as exc:
        raise SchemaError(f"first_round_uniform_frac {value!r} is not a decimal or a fraction like 1/3") from exc
    if not 0 < frac < 1:
        raise SchemaError(f"first_round_uniform_frac {value!r} is not in (0, 1)")
    return text


# main.py's sector_expansions and sector_step when absent, before --gradual_sector_growth (2026-10-07; it retired
# sector_expansions and made sector_step mandatory): growth rows and round files of that time that omit them mean 2
# (old file names drop `_step2`).
LEGACY_GROWTH_DEFAULT = 2


def _read_gradual_sector_growth(cfg: Config) -> bool:
    """Records written before the explicit mode switched growth on through ``initial_sectors`` alone."""
    return parse_bool(cfg.get("gradual_sector_growth"), missing=cfg.get("initial_sectors") is not None)


def _read_growth_setting(key: str) -> Callable[[Config], int | None]:
    """A growth setting; a growth row written before the explicit mode (no ``gradual_sector_growth`` key, and no sector
    admission, which came after it) that omits it means 2."""
    def read(cfg: Config) -> int | None:
        if cfg.get(key) is not None:
            return parse_int(cfg[key])
        old_growth_row = (cfg.get("initial_sectors") is not None and "gradual_sector_growth" not in cfg
                          and cfg.get("sector_admission_scorer") is None)
        return LEGACY_GROWTH_DEFAULT if old_growth_row else None
    return read


def growth_step_beyond_sector_admission(step: Any, initial_sectors: Any, seniorities: Iterable[int], admission_scorer: Any) -> int | None:
    """``sector_step`` as the runs table holds it: the step of a growth schedule that holds sectors back. Under sector admission
    a step that opens every one of ``seniorities`` at round 2 from ``initial_sectors`` holds nothing back (the envelope of the
    runs until 2026-11-17 where admission alone decided; main.py has no schedule since), so it reads as none, like the run
    made since, which records no step. Any other step is returned as it is. The sweep driver's
    growth_schedule_beyond_sector_admission is the same rule for its resume key (test_sector_admission checks the two agree)."""
    if _missing(step):
        return None
    step = parse_int(step)
    if _missing(admission_scorer) or _missing(initial_sectors):
        return step
    seeds = parse_senset(initial_sectors)
    return None if all(any(abs(int(sector) - seed) <= step for seed in seeds) for sector in seniorities) else step


def _read_sector_step(cfg: Config) -> int | None:
    return growth_step_beyond_sector_admission(_read_growth_setting("sector_step")(cfg), cfg.get("initial_sectors"),
                                               parse_senset(_read_senset(cfg)), cfg.get("sector_admission_scorer"))


def _legacy(knob: Knob, *, declared_by_stored_studies: bool = False) -> Knob:
    # the driver no longer has its flag
    return replace(knob, encode=None, legacy=True, default=Default.OMIT, flag=None, declared_by_stored_studies=declared_by_stored_studies)


def _read_prior(cfg: Config) -> str:
    for key, label in (("clairvoyant", "clairvoyant"), ("approx_clairvoyance_exp", "exp"),
                       ("approx_clairvoyance_boltzmann", "boltzmann")):
        if parse_bool(cfg.get(key), missing=False):
            return label
    return "uniform"


_ADAPTIVE = _method_where(lambda m: m.adaptive)
_BANDIT = _method_where(lambda m: m.family == "bandit")
_AMP_ACCESS = _method_where(lambda m: m.amp_access)

KNOBS: dict[str, Knob] = {k.name: k for k in (
    # system / state construction
    Knob(name="csf_space", label="CSF window", read=_read_space("lowest_mo_csf", "highest_mo_csf"),
         encode=_single(lambda s: ["--csf-active-spaces", json.dumps([list(parse_space(s))])]),
         canonical=_canonical_space, listable=False, stem=Stem("csf"), token="csf", ucsf_key=True),
    Knob(name="ucsf_space", label="pair window", read=_read_space("lowest_mo_ucsf", "highest_mo_ucsf"),
         encode=_single(_encode_ucsf_space), canonical=_canonical_space, listable=False, stem=Stem("ucsf"),
         token="ucsf", ucsf_key=True),
    Knob(name="senset", label=r"$\Omega$ set", read=_read_senset, encode=_single(_encode_senset),
         canonical=lambda v: format_senset(parse_senset(v)), listable=False, stem=Stem("sen"), token="sen",
         ucsf_key=True),
    _simple("angles", "pair_amplitude_source", "--pair-amplitude-source", cast=str, label="pair angles",
            missing="mp2", listable=False, choices=frozenset({"mp2", "en", "en-csf", "uniform"}), ucsf_key=True),
    Knob(name="theta_ref", label=r"$\psi_\mathrm{ref}$", read=_read_theta_ref, encode=_single(_encode_theta_ref),
         canonical=_canonical_theta_ref, applies=_en_csf, depends_on=("angles",), default=("max",),
         listable=False, ucsf_key=True),
    # Before --supplement_en_by_mp2 existed (2026-09-22) the MP2 pool fallback was always on.
    _simple("supplement_mp2", "supplement_en_by_mp2", "--supplement-en-by-mp2", cast=parse_bool,
            label="MP2 fallback", missing=True, applies=_en_csf, depends_on=("angles",), default=(False,),
            token="supmp2", ucsf_key=True),
    _simple("orbene", "orbene_source", "--orbene-source", cast=str, label="orbital energies", missing="auto",
            listable=False, choices=frozenset({"auto", "sidecar", "diag_h1", "broken"}), ucsf_key=True),
    # The orbital-energy sidecar; None = main.py's auto-detection next to the FCIDUMP.
    Knob(name="orbene_file", label="orbital-energy file", read=_read_orbene_file,
         encode=_single(lambda path: ["--orbene-input", path]), canonical=_repo_path, default=Default.OMIT,
         listable=False, config_key="orbene_input", flag="--orbene-input", ucsf_key=True),
    _simple("mp2_thrsh", "mp2_ampld_thrsh", "--mp2-ampld-thrsh", cast=parse_float, label="MP2 threshold",
            missing=0.0, default=(0.0,), ucsf_key=True),
    _simple("avo", "avo", "--avo", cast=parse_bool, label="AVO", missing=False, default=(False,), ucsf_key=True),
    # Q-SENSE's epsilon_1 screen (main.py --csf_span_weight_threshold, csf_span_screen.py): only the CSFs whose weight in the ground
    # state of H in the span of all CSFs exceeds it become states. It changes which UCSFs exist, so it keys the UCSF cache.
    # Records written before it: every CSF kept (None). For runs over a fixed set of sectors: main.py refuses it with sector
    # admission, which has no list of every sector's CSF to screen.
    _simple("csf_span_weight_threshold", "csf_span_weight_threshold", "--csf-span-weight-threshold", cast=parse_float,
            label=r"CSF-span $\epsilon_1$", default=Default.OMIT, listable=False, pp_forward=False, ucsf_key=True),
    Knob(name="prior", label="prior", read=_read_prior, encode=None, stem=Stem("prior")),
    # sampling budget and adaptive allocation. Under --rounds_policy until_energy_lowering_below_threshold (ends_by_a_threshold) a run
    # ends when a round lowers E0 by less than epsilon_1 (Ha), and each round's shots follow from its scores: the lowest-scored funded
    # state (above the score floor, in the allocation score's unit) or the highest-scored state gets the fixed shots b, every other funded
    # state in proportion to its score (adaptive_round_policies). Such a run has neither N nor R. Default policies read as None and
    # cannot be declared (leave the knob unset).
    _simple("rounds_policy", "rounds_policy", "--rounds-policy", cast=_rounds_policy_name, label="rounds policy",
            applies=_ADAPTIVE, default=Default.OMIT, listable=False, pp_forward=False,
            choices=frozenset(set(ROUNDS_POLICIES) - {DEFAULT_ROUNDS_POLICY}), stem=Stem("roundspolicy"), token="roundspolicy"),
    _simple("rounds_policy_energy_lowering_threshold", "rounds_policy_energy_lowering_threshold",
            "--rounds-policy-energy-lowering-threshold", cast=parse_float, label=r"$\epsilon_1$", applies=_ADAPTIVE,
            default=Default.OMIT, pp_forward=False, stem=Stem("roundsthreshold"), token="dE"),
    # the stop on the estimated error (plan 2026-11-24): the run ends before a round once the second-order energy of the last psi_0 over
    # every determinant outside the bag is at most delta (Ha); the energy-lowering stop stays the second stop. None: not given (every
    # run before it)
    _simple("rounds_policy_estimated_error_threshold", "rounds_policy_estimated_error_threshold",
            "--rounds-policy-estimated-error-threshold", cast=parse_float, label=r"$\delta$", applies=_ADAPTIVE,
            default=Default.OMIT, pp_forward=False, stem=Stem("estimatederrorthreshold"), token="E2le"),
    _simple("shots_per_round_policy", "shots_per_round_policy", "--shots-per-round-policy", cast=_shots_per_round_policy_name,
            label="shots-per-round rule", applies=_ADAPTIVE, default=Default.OMIT, pp_forward=False,
            choices=frozenset(set(SHOTS_PER_ROUND_POLICIES) - {DEFAULT_SHOTS_PER_ROUND_POLICY}), stem=Stem("shotspolicy"), token="shotspolicy"),
    _simple("shots_per_round_policy_fixed_shots", "shots_per_round_policy_fixed_shots", "--shots-per-round-policy-fixed-shots",
            cast=parse_int, label="$b$", applies=_ADAPTIVE, default=Default.OMIT, pp_forward=False, stem=Stem("fixedshots"), token="b"),
    _simple("shots_per_round_policy_score_floor", "shots_per_round_policy_score_floor", "--shots-per-round-policy-score-floor",
            cast=parse_float, label="score floor", applies=_ADAPTIVE, default=Default.OMIT, pp_forward=False,
            stem=Stem("scorefloor"), token="floor"),
    _simple("shots", "shots", "--shots", cast=parse_int, label="$N$", applies=lambda row: not ends_by_a_threshold(row),
            depends_on=("rounds_policy",), stem=Stem("shots")),
    _simple("rounds", "adaptive_n_rounds", "--adaptive-n-rounds", cast=parse_int, label="$R$",
            applies=lambda row: _ADAPTIVE(row) and not ends_by_a_threshold(row), depends_on=("rounds_policy",),
            pp_forward=False, stem=Stem("rounds")),
    # Retired 2026-10-07 (a uniform slice of every round): sweeps may set only 0. Old flag rows keep their recorded value, the parameter
    # of their enlarged round 1 (exploration_first_round).
    _simple("exploration", "exploration", "--exploration", cast=parse_float, label="exploration", applies=_ADAPTIVE,
            default=(0.0,), pp_forward=False, stem=Stem("exploration"), token="expl", choices=frozenset({0.0})),
    _simple("adaptation", "adaptation", "--adaptation", cast=parse_float, label="adaptation", applies=_ADAPTIVE,
            default=(1.0,), pp_forward=False, stem=Stem("adaptation"), token="adapt"),
    _simple("window", "en_bandit_window", "--en-bandit-window", cast=parse_int, label="$W$", applies=_BANDIT,
            pp_forward=False, stem=Stem("window")),
    _simple("beta", "en_bandit_beta", "--en-bandit-beta", cast=parse_float, label=r"$\beta$", applies=_BANDIT,
            default=(0.0,), pp_forward=False, stem=Stem("beta")),
    _simple("skip_unfunded", "en_bandit_skip_unfunded", "--en-bandit-skip-unfunded", cast=parse_bool,
            label="skip unfunded", missing=False, applies=_BANDIT, default=(False,), pp_forward=False,
            stem=Stem("skipunfunded", flag=True)),
    _simple("amp_access", "explicit_access_to_qsense_amplitudes", "--explicit-access-to-qsense-amplitudes",
            cast=parse_bool, label="amplitude access", missing=True, applies=_AMP_ACCESS, default=(True,),
            pp_forward=False, stem=Stem("noqsenseamp", flag=False), token="qsenseamp"),
    _simple("enrich_between_rounds", "enrich_between_rounds", "--enrich-between-rounds", cast=parse_bool,
            label="between-round spin completion", missing=False, applies=_ADAPTIVE, default=(False,),
            pp_forward=False, stem=Stem("enrichrounds", flag=True), token="enrichrounds"),
    _simple("enforce_spin_symmetry", "enforce_spin_symmetry", "--enforce-spin-symmetry",
            cast=parse_bool, label="spin-targeted solves", missing=False, default=(False,),
            pp_forward=False, stem=Stem("spin", flag=True, adaptive_only=True), token="spin"),
    # Round 1 is one uniform pool of ceil(u*N) shots, the other rounds split the rest evenly
    # (utils_sample_reallocation_optimized._round_schedule); absent = an even 1/R share. A decimal as typed, or a fraction such as "1/3".
    _simple("first_round_uniform_frac", "first_round_uniform_frac", "--first-round-uniform-frac", cast=_canonical_uniform_frac,
            label="round-1 uniform share", applies=_ADAPTIVE, default=Default.OMIT, pp_forward=False,
            stem=Stem("firstrounduniformfrac"), token="firstrounduniformfrac"),
    # Legacy (replaced by first_round_uniform_frac, 2026-10-07; plan_2026-10-06_unify_first_round_share.md maps every old setting):
    # exploration all in round 1, merged with round 1's uniform adaptation share (records before the flag: False) ...
    _legacy(_simple("exploration_first_round", "exploration_first_round", "--exploration-first-round", cast=parse_bool,
                    label="exploration in round 1", missing=False, applies=_ADAPTIVE, pp_forward=False,
                    stem=Stem("explfirstround", flag=True), token="explfirstround")),
    # ... and the share of the adaptation pool spent in round 1 (absent = an even split over all rounds).
    _legacy(_simple("first_round_share", "first_round_share", "--first-round-share", cast=parse_float, label="round-1 share",
                    applies=_ADAPTIVE, pp_forward=False, stem=Stem("firstshare"), token="firstshare")),
    # Whether the sectors a run funds expand over its rounds. Legacy as an option (main.py --gradual_sector_growth, removed
    # 2026-11-18): until then a schedule, round 1 over the states of the initial seniority sectors and at the start of every later
    # round every sector within `sector_step` of an active one, until all were active; sector admission ran inside it. Since then
    # the only expansion is sector admission from its seed sectors (initial_sectors), which records no such key. So it reads True
    # for a record with the key set, and for one without the key that has initial sectors: a run of sector admission made since,
    # or a growth run written before the option existed (2026-10-07; its missing sector_expansions / sector_step mean 2).
    # File token `_sectors` (present in the names of both).
    _legacy(replace(_simple("gradual_sector_growth", "gradual_sector_growth", "--gradual-sector-growth", cast=parse_bool,
                            label="gradual sector growth", applies=_ADAPTIVE, listable=False, pp_forward=False,
                            stem=Stem("sectors", flag=True), token="gradualsectorgrowth"), read=_read_gradual_sector_growth),
            declared_by_stored_studies=True),
    # The seed of sector admission (main.py --initial_sectors): the sectors whose states are built before round 1. In the records of
    # the growth schedule (until 2026-11-17), the sectors round 1 allocated over.
    _simple("initial_sectors", "initial_sectors", "--initial-sectors", cast=str, label="initial sectors", applies=_ADAPTIVE,
            default=Default.OMIT, listable=False, pp_forward=False, stem=Stem("sectors"), token="sectors"),
    # Legacy (retired 2026-10-07): how many rounds the old growth expanded the active sectors; growth now runs until every sector is active.
    _legacy(replace(_simple("sector_expansions", "sector_expansions", "--sector-expansions", cast=parse_int, label="sector expansions",
                            applies=_ADAPTIVE, pp_forward=False, stem=Stem("expansions"), token="expansions"),
                    read=_read_growth_setting("sector_expansions"))),
    # Legacy (main.py --sector_step, removed 2026-11-18): the step of the growth schedule, as far as it held sectors back
    # (growth_step_beyond_sector_admission: none for sector admission whose schedule opened every sector at round 2).
    _legacy(replace(_simple("sector_step", "sector_step", "--sector-step", cast=parse_int, label="sector step", applies=_ADAPTIVE,
                            pp_forward=False, stem=Stem("step"), token="step"), read=_read_sector_step),
            declared_by_stored_studies=True),
    # Sector admission (utils_sample_reallocation_optimized.adaptive_sample): from round 2 on a sector gets shots only once H
    # connects it to psi_0 and its admission score exceeds the threshold (Ha^2 for support_residual_norm, the one scorer; Ha for
    # two_state_energy_lowering, which scored the pre-built states of the runs until 2026-11-17). Records written before it
    # (2026-10-14): no admission (None).
    _simple("sector_admission_scorer", "sector_admission_scorer", "--sector-admission-scorer", cast=_sector_admission_scorer_name,
            label="sector admission",
            applies=_ADAPTIVE, default=Default.OMIT, pp_forward=False,
            choices=frozenset({"support_residual_norm", "support_residual_norm_not_squared", "two_state_energy_lowering"}),
            stem=Stem("sectoradmissionscorer")),
    _simple("sector_admission_threshold", "sector_admission_threshold", "--sector-admission-threshold", cast=parse_float,
            label="admission threshold", applies=_ADAPTIVE, default=Default.OMIT, pp_forward=False,
            stem=Stem("sectoradmissionthreshold")),
    # The en-csf angle reference (main.py --en_csf_angle_reference, en_csf_angle_options.py): previous_round_psi0 references the
    # angles of the states of admitted sectors to the previous round's psi_0. Absent (and without a file token): the default.
    # Legacy values (records and file tokens before 2026-10-20) read as current ones; the cap rule they ran under is
    # en_csf_angle_cap.
    _simple("en_csf_angle_reference", "en_csf_angle_reference", "--en-csf-angle-reference",
            cast=_en_csf_angle_option(current_en_csf_angle_reference), label="en-csf angle reference",
            missing=DEFAULT_EN_CSF_ANGLE_REFERENCE, applies=_ADAPTIVE, default=Default.OMIT, pp_forward=False,
            choices=frozenset(EN_CSF_ANGLE_REFERENCES),
            stem=Stem("encsfanglereference", absent=DEFAULT_EN_CSF_ANGLE_REFERENCE)),
    # Legacy as an option (main.py --en_csf_angle_donor_source, removed 2026-11-18): where a psi_0-referenced row without
    # direct coefficients borrowed its angle (bug ledger O-29). The driver records it for every run with psi_0-referenced
    # angles (since then always round_admitted_candidates: the sectors admitted in the round); absent: the default.
    _legacy(_simple("en_csf_angle_donor_source", "en_csf_angle_donor_source", "--en-csf-angle-donor-source",
                    cast=_en_csf_angle_option(current_en_csf_angle_donor_source), label="en-csf donor source",
                    missing=DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE, applies=_ADAPTIVE, pp_forward=False,
                    choices=frozenset(EN_CSF_ANGLE_DONOR_SOURCES),
                    stem=Stem("encsfangledonorsource", absent=DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE)),
            declared_by_stored_studies=True),
    # Which en-csf angles are capped at pi/4 (en_csf_angle_options.EN_CSF_ANGLE_CAP_RULES), read only: recorded by the
    # driver since 2026-10-20 (every angle), else what the record's legacy angle reference implies (psi_ref's own rows).
    Knob(name="en_csf_angle_cap", label=r"$\pi/4$ cap", read=_read_en_csf_angle_cap, encode=None, applies=_en_csf,
         depends_on=("angles",), default=Default.OMIT, listable=False, choices=frozenset(EN_CSF_ANGLE_CAP_RULES),
         config_key="en_csf_angle_cap"),
    # The cap's magnitude (main.py --en_csf_angle_cap_magnitude, en_csf_angle_options.EN_CSF_ANGLE_CAP_MAGNITUDES; owner,
    # 2026-11-11): pi/4 unless set, and records without it ran at pi/4. Feeds the UCSF key. No file token: an experiment
    # directory holds one value (the driver refuses a second).
    _simple("en_csf_angle_cap_magnitude", "en_csf_angle_cap_magnitude", "--en-csf-angle-cap-magnitude",
            cast=_en_csf_angle_option(current_en_csf_angle_cap_magnitude), label="EN-CSF angle cap",
            missing=DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE, applies=_en_csf, depends_on=("angles",), default=Default.OMIT,
            listable=False, pp_forward=False, choices=frozenset(EN_CSF_ANGLE_CAP_MAGNITUDES), token="anglecap",
            ucsf_key=True),
    # The order of a UCSF's pair rotations (main.py --ucsf_pair_excitation_order, ucsf_pair_excitation_orders.py; 2026-11-15). The
    # rotations do not commute, so the order defines the state and feeds the UCSF key. Records written before it, and undeclared:
    # DEFAULT_PAIR_ORDER. Sector admission needs an order computed from the sector alone (main.validate_arguments).
    _simple("pair_order", "ucsf_pair_excitation_order", "--ucsf-pair-excitation-order", cast=str, label="pair order",
            missing=DEFAULT_PAIR_ORDER, default=Default.OMIT, listable=False, pp_forward=False,
            choices=frozenset(PAIR_ORDERS), token="pairorder", ucsf_key=True),
    # Per-state RNG streams (main.py --per_state_seeding, docs/per_state_seeding.tex): same law per run, common
    # random numbers across runs that share a seed. Records written before the flag existed used the shared stream.
    _simple("per_state_seeding", "per_state_seeding", "--per-state-seeding", cast=parse_bool,
            label="per-state seeding", missing=False, default=(False,), listable=False, pp_forward=False,
            token="perstateseed"),
    # Flat draws (main.py --flat_sampling_within_each_state, utils_sample_reallocation_optimized.adaptive_sample): each state's shots with
    # probability 1/n over the n determinants it lists instead of |c|^2, a classical control (owner, 2026-11-04). No file token: an
    # experiment directory holds one value. Records written before it drew |c|^2.
    _simple("flat_sampling_within_each_state", "flat_sampling_within_each_state", "--flat-sampling-within-each-state",
            cast=parse_bool, label="flat draws within each state", missing=False, default=(False,), listable=False,
            pp_forward=False, token="flatwithinstate"),
    _simple("tol", "eigensolver_tol", "--eigensolver-tol", cast=parse_float, label="eigensolver tol",
            default=Default.OMIT, pp_forward=False, stem=Stem("tol", adaptive_only=True)),
    # post-processing (read_only diagonalization of stored samples)
    _simple("enrich", "enrich_samples", "--enrich-samples", cast=parse_bool, label="spin completion",
            stage="processing", default=(True,)),
    _simple("split_spins", "split_spins", "--split-spins", cast=parse_bool, label="split spins",
            stage="processing", default=(False,)),
    # Legacy (retired 2026-10-14): post-sampling seniority filter on the --read_only path; records written with it still load.
    _legacy(_simple("sen_gt", "sen_greater_than", "--sen-greater-than", cast=parse_int, label=r"$\Omega >$ filter",
                    stage="processing", listable=False)),
    Knob(name="pp_rot", label="post-sampling rotation", stage="processing",
         read=lambda cfg: read_pp_rot(cfg.get("rotate_orbitals"), cfg.get("rotation_gradient_method"),
                                      cfg.get("rotation_max_macro")),
         encode=_encode_pp_rot, canonical=_canonical_pp_rot, default=(NO_ROTATION,), token="pprot"),
)}

# experiments/parameter_sweep_standard_sqd.py (UCJ-SQD) shares the shots/split-spins/rotation flags
UCJ_KNOBS: dict[str, Knob] = {
    "reps": _simple("reps", "reps", "--reps", cast=parse_int, label="UCJ reps"),
    "ccsd_reference": _simple("ccsd_reference", "ccsd_reference", "--ccsd-reference", cast=str,
                              label="CCSD reference basis", choices=frozenset({'input', 'hf'}),
                              default=Default.OMIT, listable=False),
    "allow_nonconverged_ccsd": _simple("allow_nonconverged_ccsd", "allow_nonconverged_ccsd",
                                       "--allow-nonconverged-ccsd", cast=parse_bool,
                                       label="accept unconverged CCSD", default=Default.OMIT, listable=False),
    "tol": _simple("tol", "eigensolver_tol", "--eigensolver-tol", cast=parse_float,
                   label="eigensolver tol", default=Default.OMIT, listable=False),
    **{name: KNOBS[name] for name in ("shots", "split_spins")},
    # standard_sqd.py --pool_alpha_and_beta_strings, through the driver's --pool-alpha-and-beta-strings (2026-11-25): with split spins on,
    # the solve diagonalizes U x U, U = the sampled alpha and beta strings pooled (the published closed-shell recipe), instead of A x B.
    # Declared only as true: a study without it runs A x B, so no stored experiment name or call changes; the experiment name gains the
    # token poolalphaandbetastrings. Records without the field ran A x B (load._parse_ucj_row).
    "pool_alpha_and_beta_strings": _simple("pool_alpha_and_beta_strings", "pool_alpha_and_beta_strings", "--pool-alpha-and-beta-strings",
                                           cast=parse_bool, label="pooled alpha and beta strings", missing=False,
                                           default=Default.OMIT, listable=False, choices=frozenset({True})),
    "pp_rot": KNOBS["pp_rot"],
}


def ucj_driver_args(knob_values: KnobValues) -> list[str]:
    """UCJ sweep-driver argv; tolerance is optional, rotation defaults to none."""
    unknown = sorted(set(knob_values) - set(UCJ_KNOBS))
    if unknown:
        raise SchemaError(f"unknown UCJ knob(s) {unknown}; known: {sorted(UCJ_KNOBS)}")
    argv: list[str] = []
    for name, knob in UCJ_KNOBS.items():
        if name in ("tol", "ccsd_reference", "allow_nonconverged_ccsd", "pool_alpha_and_beta_strings") and not knob_values.get(name):
            continue
        values = knob_values.get(name) or (knob.defaults() if name == "pp_rot" else None)
        if not values:
            raise SchemaError(f"UCJ sweeps must set {name!r}")
        argv += knob.argv(values)
    return argv

_ORDER = {name: i for i, name in enumerate(KNOBS)}
for _knob in KNOBS.values():
    assert all(_ORDER[d] < _ORDER[_knob.name] for d in _knob.depends_on), f"{_knob.name} precedes its dependencies"


def normalize_config(cfg: Config, *, kind: RecordKind) -> dict[str, Any]:
    """Canonical knob values of one record's ``config``.

    Sample-only records leave processing knobs ``None``: the driver drops them from
    sample-only configs.
    """
    row: dict[str, Any] = {"method": read_method(cfg)}
    for knob in KNOBS.values():
        if (knob.stage == "processing" and kind == "sample") or not knob.applies(row):
            row[knob.name] = None
            continue
        try:
            row[knob.name] = knob.read(cfg)
        except (KeyError, TypeError, ValueError) as exc:
            raise SchemaError(f"cannot read knob {knob.name!r}: {exc}") from exc
    return row


def _probe(knob_values: KnobValues, method: str) -> dict[str, Any]:
    """First value of every knob, defaults filled in, for evaluating ``Knob.applies``."""
    unknown = sorted(set(knob_values) - set(KNOBS))
    if unknown:
        raise SchemaError(f"unknown knob(s) {unknown}; known: {sorted(KNOBS)}")
    probe: dict[str, Any] = {"method": method}
    for knob in KNOBS.values():
        values = knob_values.get(knob.name) or knob.defaults()
        if values:
            probe[knob.name] = knob.canonical(values[0])
    return probe


def applicable_knobs(knob_values: KnobValues, method: str) -> dict[str, Sequence[Any]]:
    """The subset of a sweep's knob values that applies to ``method`` (e.g. no window for ``en``)."""
    probe = _probe(knob_values, method)
    return {name: values for name, values in knob_values.items() if KNOBS[name].applies(probe)}


def in_round_stem(knob: Knob, method: str) -> bool:
    """Whether main.py writes this knob's value into ``method``'s round-file names."""
    return knob.stem is not None and (not knob.stem.adaptive_only or METHODS[method].adaptive)


def driver_args(knob_values: KnobValues, method: str, *, call: Call) -> list[str]:
    """Driver argv for one invocation of ``method``.

    ``sample_only`` and ``full`` calls get the method flags and every knob that applies to
    the method; ``processing`` (``--from-samples``) calls only ``pp_forward`` knobs, the
    rest riding along from the sample-only records. A sample-only call still passes one
    value of each processing knob (the driver drops them from the saved config, but would
    otherwise cross its own defaults and duplicate every sample). A sampling call may not
    sweep several values of a knob absent from main.py's round-file names: its parallel
    workers would overwrite each other's round-history and allocation files.
    """
    probe = _probe(knob_values, method)
    argv = [] if call == "processing" else method_args(method)
    for knob in KNOBS.values():
        values = knob_values.get(knob.name)
        if not knob.applies(probe):
            if values is not None:
                raise SchemaError(f"knob {knob.name!r} does not apply to method {method!r}")
            continue
        if values is not None:
            knob.check(values)
            if knob.declared_by_stored_studies and call != "processing":
                # a processing call reads stored samples and passes no sampling knob: it is the one call still made for them
                raise SchemaError(f"knob {knob.name!r} is declared, and main.py no longer has its option: the experiment's "
                                  "stored records load and report, but it cannot be run")
        if knob.encode is None or (call == "processing" and not knob.pp_forward):
            continue
        if values is None:
            if knob.default is Default.REQUIRED:
                raise SchemaError(f"sweep must set knob {knob.name!r} for method {method!r}")
            values = knob.defaults()
        if call == "sample_only" and knob.stage == "processing":
            values = list(values)[:1]
        if call != "processing" and len(values) > 1 and not in_round_stem(knob, method):
            raise SchemaError(f"knob {knob.name!r} is not in main.py's round-file names, so one sampling "
                              f"call cannot sweep {list(values)}; give each value its own group or sweep")
        if values:
            argv += knob.argv(values)
    return argv
