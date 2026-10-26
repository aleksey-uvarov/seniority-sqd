"""Booktabs tables; presentation stays separate from numerical summaries."""
from __future__ import annotations
from pathlib import Path
import re

import pandas as pd


ESCAPES = {'\\': r'\textbackslash{}', '_': r'\_', '%': r'\%', '&': r'\&', '#': r'\#', '^': r'\^{}', '$': r'\$', '{': r'\{',
           '}': r'\}', '~': r'\textasciitilde{}', '<': r'\textless{}', '>': r'\textgreater{}',
           '\u201c': '``', '\u201d': "''", '\u2013': '--', '\u2014': '---'}     # the caption fonts have no curly quotes or dashes


def escape(text: str) -> str:
    """Plain text made safe for LaTeX: its special characters, ``$`` included; the ``<``/``>`` of an expectation value (``<S^2>``, no space
    inside) as angle brackets, any other one as the comparison sign (``D_res > 1e-6``)."""
    pieces = re.split(r'<([^<>\s]+)>', text)        # odd pieces: the insides of <...>
    chars = lambda piece: ''.join(ESCAPES.get(char, char) for char in piece)     # noqa: E731
    return ''.join(rf'$\langle${chars(piece)}$\rangle$' if i % 2 else chars(piece) for i, piece in enumerate(pieces))


def escape_outside_math(text: str) -> str:
    """Text written for matplotlib (``N$_2$``, ``D$_\\mathrm{res}$``, ``capped at $\\pi/4$``) made safe for LaTeX: escaped outside
    ``$...$``, its math kept as math; with a lone ``$`` all of it is escaped. Captions and table labels use it, since their labels come from
    the figures."""
    pieces = text.split('$')
    if len(pieces) % 2 == 0:       # an odd number of dollars: no math
        return escape(text)
    return ''.join(f'${piece}$' if i % 2 else escape(piece) for i, piece in enumerate(pieces))


def write_table(frame: pd.DataFrame, path: str | Path, caption: str, *, long: bool = False, raw: bool = False) -> None:
    """Write ``frame`` as a LaTeX table; ``long`` tables (``longtable``) break across pages. With ``raw`` the cells
    , headers and caption are already LaTeX (built with :func:`escape`, ``\\underline``, ...) and are written as they are."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    caption = caption if raw else escape_outside_math(caption)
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
