"""The name of a seed determinant: main.py --seed_reference_name, required with --seed_reference_determinant (owner, 2026-12-06).

The name, not the determinant, goes into main.py's export file names, as the token ``_<name>`` (``_AF_seed``), so that a long
determinant cannot push a name past 255 bytes (bug ledger R-54). The cache keys keep the determinant and never see the name.

The rule keeps sqdlab.layout.ROUND_FILE, the one parser of those names, unambiguous: words of letters and digits joined by
single underscores; no word begins with a token main.py writes in the adaptive infix around the name; no word is seed<digits>,
the random seed's token in the driver's sample-file names and main.py's rotation-output names.
"""
from __future__ import annotations

import re
from typing import List, Optional

# words of letters and digits joined by single underscores
NAME_PATTERN = re.compile(r"[A-Za-z0-9]+(?:_[A-Za-z0-9]+)*")
# the tokens main.py writes in its adaptive infix before and after the name (main.export_file_stem, sqdlab.layout.ROUND_FILE)
TOKENS_A_WORD_MAY_NOT_BEGIN_WITH = ("tol", "enrichrounds", "spinS", "explfirstround", "sectors", "expand", "step", "firstshare",
                                    "firstrounduniformfrac", "admit", "angleref", "donors", "window", "beta", "skipunfunded",
                                    "noqsenseamp")
# the random seed's token (the driver's sampled_sds_..._seed<digits>_..., main.py's rotated_FCIDUMP_..._seed<digits>_...)
RANDOM_SEED_WORD = re.compile(r"seed\d+")


def name_errors(name: Optional[str]) -> List[str]:
    """What is wrong with a seed name; empty when it is a valid one."""
    if not name:
        return ["is empty"]
    if not NAME_PATTERN.fullmatch(name):
        return ["must be words of letters and digits joined by single underscores (e.g. AF_seed)"]
    errors = []
    for word in name.split("_"):
        token = next((token for token in TOKENS_A_WORD_MAY_NOT_BEGIN_WITH if word.startswith(token)), None)
        if token is not None:
            errors.append(f"has the word {word!r}, which begins with the file-name token {token!r}")
        elif RANDOM_SEED_WORD.fullmatch(word):
            errors.append(f"has the word {word!r}, the random seed's file-name token")
    return errors


def file_token(name: str) -> str:
    """The export file-name token of a seed name, where --initial_sectors writes _sectors<value>."""
    return f"_{name}"
