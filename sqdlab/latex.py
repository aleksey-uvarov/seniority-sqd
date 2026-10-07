"""Booktabs tables; presentation stays separate from numerical summaries."""
from __future__ import annotations
from pathlib import Path

import pandas as pd


ESCAPES = {'\\': r'\textbackslash{}', '_': r'\_', '%': r'\%', '&': r'\&', '#': r'\#', '^': r'\^{}', '$': r'\$', '{': r'\{',
           '}': r'\}', '~': r'\textasciitilde{}', '<': r'$\langle$', '>': r'$\rangle$'}


def escape(text: str) -> str:
    """Plain text made safe for LaTeX: its special characters, and the ``<``/``>`` of ``<S^2>`` as angle brackets."""
    return ''.join(ESCAPES.get(char, char) for char in text)


def write_table(frame: pd.DataFrame, path: str | Path, caption: str, *, long: bool = False, raw: bool = False) -> None:
    """Write ``frame`` as a LaTeX table; ``long`` tables (``longtable``) break across pages. With ``raw`` the cells
    , headers and caption are already LaTeX (built with :func:`escape`, ``\\underline``, ...) and are written as they are."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    caption = caption if raw else escape(caption)
    text = frame.to_latex(index=False, escape=not raw, na_rep='--', longtable=long, float_format=lambda x: f'{x:.0f}' if abs(x) >= 1e4 else f'{x:.4g}',
                          caption=caption)
    path.write_text(boxed_caption(text, caption))


def boxed_caption(text: str, caption: str) -> str:
    """The table's caption as ``\\caption[first sentence]{\\parbox{\\linewidth}{caption}}``: LaTeX first sets a caption on one line to see
    whether it fits, and a caption of several thousand characters overflows that box ("Dimension too large"); a parbox has the line's width.
    A longtable's continuation pages get ``(continued)`` instead of the whole caption again."""
    end = caption.find('. ')
    short = caption if end < 0 else caption[:end]
    if short.count('$') % 2 or short.count('{') != short.count('}'):          # cut inside math or a group: the list of tables gets the whole caption
        short = caption
    text = text.replace(f'\\caption[]{{{caption}}}', '\\caption[]{(continued)}')
    return text.replace(f'\\caption{{{caption}}}', f'\\caption[{{{short}}}]{{\\parbox[t]{{\\linewidth}}{{{caption}}}}}')
