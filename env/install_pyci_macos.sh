#!/usr/bin/env bash
# Build & install PyCI (https://github.com/theochem/pyci) into this repo's
# uv-managed .venv on macOS.
#
# Why this exists: PyCI (the "qc-PyCI" PyPI package) only ships manylinux/
# musllinux wheels, so on macOS it must be built from source, which is what
# env/Dockerfile does for the Linux container (git clone + make + pip
# install). Two macOS-specific problems make that not just work here:
#
#   1. Apple's clang/libc++ rejects PyCI's SpookyHash call because its
#      `Hash` typedef (`std::pair<unsigned long, unsigned long>`) doesn't
#      match `uint64_t` (which is `unsigned long long` on macOS, vs.
#      `unsigned long` on Linux/glibc) — a real type mismatch, not just a
#      warning. We patch the call site to reinterpret_cast the pointers
#      (safe: both are 8-byte integer types on this platform).
#   2. Even after that fix, a very new Apple clang/libc++ (seen here:
#      clang 21) fails to compile PyCI's custom argsort iterator
#      (`sort_with_arg::value_iterator_t` in sparseop.cpp) against libc++'s
#      newer, stricter std::sort. Homebrew's GCC doesn't have this issue,
#      so we build with it instead (`brew install gcc` if you don't have
#      it).
#
# Because PyCI isn't a declared uv/PyPI dependency (no macOS wheels to
# resolve), `uv sync` doesn't know about it and will uninstall it as an
# "extraneous" package on every sync. Re-run this script whenever that
# happens.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="$REPO_ROOT/.pyci-build/pyci"
VENV_PY="$REPO_ROOT/.venv/bin/python3"

if [ ! -x "$VENV_PY" ]; then
    echo "error: $VENV_PY not found — run 'uv sync' first" >&2
    exit 1
fi

if ! command -v gcc-16 >/dev/null 2>&1 || ! command -v g++-16 >/dev/null 2>&1; then
    echo "error: gcc-16/g++-16 not found — run 'brew install gcc'" >&2
    exit 1
fi

if [ ! -d "$BUILD_DIR" ]; then
    echo "Cloning theochem/pyci into $BUILD_DIR ..."
    mkdir -p "$(dirname "$BUILD_DIR")"
    git clone --depth 1 https://github.com/theochem/pyci.git "$BUILD_DIR"
fi

PYCI_HEADER="$BUILD_DIR/pyci/include/pyci.h"
if ! grep -q "reinterpret_cast<uint64_t \*>(&h.first)" "$PYCI_HEADER"; then
    echo "Patching $PYCI_HEADER for macOS uint64_t/unsigned-long mismatch ..."
    python3 - "$PYCI_HEADER" <<'PYEOF'
import sys
path = sys.argv[1]
old = "    SpookyHash::Hash128(reinterpret_cast<const void *>(data), length * sizeof(U), &h.first, &h.second);"
new = (
    "    SpookyHash::Hash128(reinterpret_cast<const void *>(data), length * sizeof(U),\n"
    "                         reinterpret_cast<uint64_t *>(&h.first), reinterpret_cast<uint64_t *>(&h.second));"
)
text = open(path).read()
if old not in text:
    raise SystemExit(f"error: expected line not found in {path} — upstream pyci.h may have changed")
open(path, "w").write(text.replace(old, new))
PYEOF
fi

echo "Building PyCI with Homebrew GCC ..."
make -C "$BUILD_DIR" clean
make -C "$BUILD_DIR" PYTHON="$VENV_PY" CC=gcc-16 CXX=g++-16

echo "Installing into $REPO_ROOT/.venv ..."
cd "$REPO_ROOT" && uv pip install --reinstall "$BUILD_DIR"

"$VENV_PY" -c "import pyci; print('pyci OK:', pyci.__file__)"
