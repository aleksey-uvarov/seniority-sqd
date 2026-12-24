"""A fingerprint of the code a computation runs: the repository modules its entry scripts import, directly or not, each read as a
syntax tree without docstrings, so comments, spacing, blank lines and docstrings do not change it. Nothing is written to disk.
The trees are Python's own, so another Python minor version may give another fingerprint for the same code."""
import ast
import hashlib
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent


def module_file(name: str, roots: list[Path]) -> Path | None:
    """The repository file of module ``name`` under one of ``roots``; None for a module outside the repository."""
    parts = name.split('.')
    for root in roots:
        for candidate in (root.joinpath(*parts).with_suffix('.py'), root.joinpath(*parts, '__init__.py')):
            if candidate.is_file():
                return candidate.resolve()
    return None


def imported_files(path: Path, tree: ast.AST, roots: list[Path]) -> set[Path]:
    """The repository files ``tree`` (of ``path``) imports anywhere in its body; ``from a import b`` counts a.b when b is a module."""
    found = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            names = [alias.name for alias in node.names]
            search = roots
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                package = path.parents[node.level - 1]
                search = [package]
                base = node.module or ''
            else:
                search, base = roots, node.module
            names = [base] if base else []
            names += [f'{base}.{alias.name}' if base else alias.name for alias in node.names]
        else:
            continue
        for name in names:
            parts = name.split('.')
            for k in range(1, len(parts) + 1):      # a package's __init__ runs before its submodule
                file = module_file('.'.join(parts[:k]), search)
                if file is not None:
                    found.add(file)
    return found


def without_docstrings(tree: ast.AST) -> ast.AST:
    """``tree`` with the docstring of every module, class and function removed."""
    for node in ast.walk(tree):
        if (isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) and node.body
                and isinstance(node.body[0], ast.Expr) and isinstance(node.body[0].value, ast.Constant)
                and isinstance(node.body[0].value.value, str)):
            node.body = node.body[1:] or [ast.Pass()]
    return tree


def code_fingerprint(entry_scripts: list[Path], roots: list[Path] | None = None) -> str:
    """16 hex digits of the SHA-256 of the syntax trees of ``entry_scripts`` and every repository module they import."""
    roots = roots or [REPO_ROOT]
    pending, seen, digest = [p.resolve() for p in entry_scripts], set(), hashlib.sha256()
    while pending:
        path = pending.pop()
        if path in seen:
            continue
        seen.add(path)
        tree = ast.parse(path.read_text(), filename=str(path))
        pending.extend(imported_files(path, tree, [path.parent, *roots]) - seen)
    for path in sorted(seen):
        tree = without_docstrings(ast.parse(path.read_text(), filename=str(path)))
        digest.update(f'{path.relative_to(REPO_ROOT)}\n{ast.dump(tree)}\n'.encode())
    return digest.hexdigest()[:16]
