"""Booktabs tables; presentation stays separate from numerical summaries."""
from __future__ import annotations
from pathlib import Path
import re

import pandas as pd


ESCAPES = {'\\': r'\textbackslash{}', '_': r'\_', '%': r'\%', '&': r'\&', '#': r'\#', '^': r'\^{}', '$': r'\$', '{': r'\{',
           '}': r'\}', '~': r'\textasciitilde{}', '<': r'\textless{}', '>': r'\textgreater{}',
           '\u201c': '``', '\u201d': "''", '\u2013': '--', '\u2014': '---'}     # the caption fonts have no curly quotes or dashes


def escape(text: str) -> str:
    """Plain text made safe for LaTeX; ``<x>`` without spaces (``<S^2>``) becomes angle brackets, any other ``<`` or ``>`` a comparison."""
    pieces = re.split(r'<([^<>\s]+)>', text)        # odd pieces: the insides of <...>

    def escaped(piece: str) -> str:
        return ''.join(ESCAPES.get(char, char) for char in piece)

    return ''.join(rf'$\langle${escaped(piece)}$\rangle$' if i % 2 else escaped(piece) for i, piece in enumerate(pieces))


def escape_outside_math(text: str) -> str:
    """Matplotlib text (``N$_2$``) made safe for LaTeX: escaped outside ``$...$``, its math kept; with a lone ``$``, all escaped."""
    pieces = text.split('$')
    if len(pieces) % 2 == 0:       # an odd number of dollars: no math
        return escape(text)
    return ''.join(f'${piece}$' if i % 2 else escape(piece) for i, piece in enumerate(pieces))


def write_table(frame: pd.DataFrame, path: str | Path, caption: str, *, long: bool = False, raw: bool = False) -> None:
    """Write ``frame`` as a LaTeX table with ``caption``.
    ``long``: a longtable, which breaks across pages; ``raw``: cells, headers and caption are LaTeX already, written as they are."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    caption = caption if raw else escape_outside_math(caption)
    text = frame.to_latex(index=False, escape=not raw, na_rep='--', longtable=long,
                          float_format=lambda x: f'{x:.0f}' if abs(x) >= 1e4 else f'{x:.4g}',
                          caption=caption)
    path.write_text(boxed_caption(text, caption))


def boxed_caption(text: str, caption: str) -> str:
    """The caption in a parbox, since a long caption overflows LaTeX's one-line trial box; longtable continuations read ``(continued)``."""
    end = caption.find('. ')
    short = caption if end < 0 else caption[:end]
    if short.count('$') % 2 or short.count('{') != short.count('}'):          # cut inside math or a group: the list of tables gets the whole caption
        short = caption
    text = text.replace(f'\\caption[]{{{caption}}}', '\\caption[]{(continued)}')
    return text.replace(f'\\caption{{{caption}}}', f'\\caption[{{{short}}}]{{\\parbox[t]{{\\linewidth}}{{{caption}}}}}')
