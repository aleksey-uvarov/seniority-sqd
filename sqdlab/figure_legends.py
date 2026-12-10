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
    if label.startswith('SQuAD'):
        return 'SQuAD'
    return label.strip(' ,;')


def compact(fig: Figure) -> list[str]:
    """Shorten the existing legend, returning the full changed entries for the caption."""
    entries = getattr(fig, 'legend_entries', {})
    counts = Counter(short_label(label) for label in entries)
    numbers = Counter()
    renamed = {}
    for old in entries:
        short = short_label(old)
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
                matches = [new for old, new in renamed.items() if short_label(label) == short_label(old)]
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


def grouped(fig: Figure, *, enlarge: bool = False, column_counts: tuple[int, ...] | None = None, at_most_the_axis_labels: bool = False) -> bool:
    """Place the largest clear grouped legend inside the original-sized figure.

    Figure dimensions, axis/title/tick fonts, inset positions and data limits stay
    unchanged. Reduce legend type only as needed to fit the available clear space.
    """
    if not getattr(fig, 'legend_entries', {}):
        return False
    fig.caption_legend_original_canvas = fig.get_size_inches().tolist()
    label_sizes = [axis.label.get_fontsize() for ax in fig.axes for axis in (ax.xaxis, ax.yaxis) if axis.label.get_text()]
    target = float(np.median(label_sizes)) if label_sizes else plots.LEGEND_SIZE
    ratios = tuple(np.linspace(1.2, .3, 73)) if enlarge else LEGEND_FONT_RATIOS
    if at_most_the_axis_labels and label_sizes:          # owner, 2026-12-09: the legend visibly smaller than every axis label
        ratios = tuple(r for r in ratios if target * r <= plots.largest_legend_size(fig) + 1e-9)
    sizes = tuple(target * ratio / plots.REFERENCE_SIZE for ratio in ratios)
    widths = tuple(np.linspace(.94, .22, 37)) if enlarge else LEGEND_WIDTHS
    if plots.legend_into_a_panel(fig, size_factors=sizes, width_fractions=widths,
                                avoid_error_bars=True, compact_spacing=True,
                                label_spacing=.1 if enlarge else None, column_counts=column_counts):
        return True
    raise RuntimeError('No clear in-panel legend placement at the original figure dimensions.')
