"""Compact legends for the caption-only benchmark and ablation figures (owner, 2026-12-08)."""
from __future__ import annotations

from collections import Counter
import re

import numpy as np
from matplotlib.figure import Figure

from . import plots


def short_label(label: str) -> str:
    """Short display text; the original entry is retained in the caption."""
    label = re.sub(r'[,;]?\s*spin-(?:pure|contaminated)\b.*', '', label)
    label = re.sub(r'[,;]\s*(?:lowest root of any spin|singlet enforced|split spins (?:on|off))', '', label)
    label = re.sub(r'\bdeterminants\b', 'SDs', label)
    label = label.replace('sampled SDs only', 'sampled SDs').replace('product of strings', 'Cartesian product')
    label = label.replace('Adaptive sector admission', 'Adaptive sectors').replace('adaptive sector admission', 'adaptive sectors')
    label = label.replace('adaptive shot allocation', 'adaptive allocation').replace('Adaptive shot allocation', 'Adaptive allocation')
    label = label.replace(' (uniform random bitstrings + configuration recovery)', '')
    # the two longest ablation entries, shorter (owner, 2026-12-09)
    label = label.replace('Adaptive sectors + adaptive allocation', 'Adaptive sectors and allocation')
    label = label.replace('Adaptive sectors + uniform sampling over all SDs of a sector', 'Adaptive sectors and allocation + uniform sampling')
    for short, name in BASELINE_NAMES.items():
        label = label.replace(short, name)
    if label.startswith('SQuAD'):
        return 'SQuAD'
    return label.strip(' ,;')


# the baselines as the manuscript names them (supervisor's draft, 2026-12-15); Random-CR's own set is the one configuration recovery returns
BASELINE_NAMES = {'UCJ-SQD (Cartesian product)': 'UCJ-SQD, Cartesian product', 'UCJ-SQD (sampled SDs)': 'UCJ-SQD, sampled determinants',
                  'Random-CR (Cartesian product)': 'Random-CR, Cartesian product', 'Random-CR (sampled SDs)': 'Random-CR, recovered determinants'}

# the ablation figures' arms as the manuscript names them (supervisor's draft, 2026-12-15); the caption keeps the full entries
ABLATION_ARM_NAMES = {'Adaptive sectors and allocation': 'SQuAD',
                      'Adaptive sectors + uniform allocation': 'Equal shots per sector',
                      'Adaptive sectors and allocation + uniform sampling': 'Uniform within sector',
                      'Fixed sectors + uniform allocation': 'Fixed sector list'}

# an HCI seed named by its shell (supervisor's draft, 2026-12-15)
HCI_SEED_SHELLS = {'HF': 'closed shell', 'AF': 'open shell'}


def hci_seed_named_by_its_shell(label: str) -> str:
    """HCI without its thresholds (the caption keeps them), its seed named by its shell:
    ``HCI ($\\epsilon$ from 1e-3 to 5e-5), AF seed, spin completed every iteration`` -> ``HCI, open shell + spin completion``."""
    if not label.startswith('HCI'):
        return label
    label = re.sub(r' \(\$\\epsilon\$[^)]*\)', '', label)
    label = re.sub(r'\b(HF|AF) seed\b', lambda match: HCI_SEED_SHELLS[match.group(1)], label)
    return label.replace(', spin completed every iteration', ' + spin completion')


def compact(fig: Figure, hci_seed_named_by_shell: bool = False, ablation_arm_names: bool = False) -> list[str]:
    """Shorten the existing legend, returning the full changed entries for the caption.
    ``hci_seed_named_by_shell``: HCI named by :func:`hci_seed_named_by_its_shell`;
    ``ablation_arm_names``: the ablation arms named by :data:`ABLATION_ARM_NAMES`."""
    def shorten(label: str) -> str:
        short = short_label(label)
        short = hci_seed_named_by_its_shell(short) if hci_seed_named_by_shell else short
        return ABLATION_ARM_NAMES.get(short, short) if ablation_arm_names else short
    entries = getattr(fig, 'legend_entries', {})
    counts = Counter(shorten(label) for label in entries)
    numbers = Counter()
    renamed = {}
    for old in entries:
        short = shorten(old)
        numbers[short] += 1
        renamed[old] = f'{short} ({numbers[short]})' if counts[short] > 1 else short
    fig.legend_entries = {renamed[old]: handle for old, handle in entries.items()}
    for old, handle in entries.items():
        handle.set_label(renamed[old])
    for ax in fig.axes:
        for handle, label in zip(*ax.get_legend_handles_labels()):
            if label in renamed:
                handle.set_label(renamed[label])
            else:
                # The original artist may precede shared-part removal and spin tagging.
                matches = [new for old, new in renamed.items() if shorten(label) == shorten(old)]
                if len(set(matches)) == 1:
                    handle.set_label(matches[0])
    for legend in [*fig.legends, *(ax.get_legend() for ax in fig.axes)]:
        if legend is not None:
            legend.remove()
    if fig.legend_entries:
        fig.legend(list(fig.legend_entries.values()), list(fig.legend_entries), loc='upper center', bbox_to_anchor=(.5, 0),
                   ncol=min(3, len(fig.legend_entries)), fontsize=plots.LEGEND_SIZE, frameon=False)
    return [f'Legend details for {renamed[old]}: {old}' for old in entries if renamed[old] != old]


# Preserve the original figure dimensions and typography. Fit the legend to them.
LEGEND_FONT_RATIOS = tuple(np.linspace(1.0, .3, 15))
LEGEND_WIDTHS = (.94, .85, .75, .65, .55, .45, .35, .3, .26, .22)


def grouped(fig: Figure, *, enlarge: bool = False, column_counts: tuple[int, ...] | None = None, at_most_the_axis_labels: bool = False,
            finer_sizes: bool = False, corner_groups: plots.CornerGroups | None = None) -> bool:
    """Place the largest clear grouped legend inside the original-sized figure.

    Figure dimensions, axis/title/tick fonts, inset positions and data limits stay
    unchanged. Reduce legend type only as needed to fit the available clear space.
    ``finer_sizes``: the enlarge search in steps ten times finer (its sizes kept among them), so larger text elsewhere costs no size step.
    """
    if not getattr(fig, 'legend_entries', {}):
        return False
    fig.caption_legend_original_canvas = fig.get_size_inches().tolist()
    label_sizes = [axis.label.get_fontsize() for ax in fig.axes for axis in (ax.xaxis, ax.yaxis) if axis.label.get_text()]
    target = float(np.median(label_sizes)) if label_sizes else plots.LEGEND_SIZE
    ratios = tuple(np.linspace(1.2, .3, 721 if finer_sizes else 73)) if enlarge else LEGEND_FONT_RATIOS
    if at_most_the_axis_labels and label_sizes:          # owner, 2026-12-09: the legend visibly smaller than every axis label
        ratios = tuple(r for r in ratios if target * r <= plots.largest_legend_size(fig) + 1e-9)
    sizes = tuple(target * ratio / plots.REFERENCE_SIZE for ratio in ratios)
    widths = tuple(np.linspace(.94, .22, 37)) if enlarge else LEGEND_WIDTHS
    if plots.legend_into_a_panel(fig, size_factors=sizes, width_fractions=widths,
                                avoid_error_bars=True, compact_spacing=True,
                                label_spacing=.1 if enlarge else None, column_counts=column_counts, corner_groups=corner_groups):
        return True
    raise RuntimeError('No clear in-panel legend placement at the original figure dimensions.')
