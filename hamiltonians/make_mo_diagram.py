#!/usr/bin/env python3
r"""
make_mo_diagram.py
===================

Generate copy-pasteable TikZ code for a two-panel molecular-orbital energy
diagram, drawn to scale from real orbital energies stored in .npy files —
replacing the schematic (not-to-scale) version of fig:mo_comparison.

INPUT ASSUMPTIONS (read before running)
----------------------------------------
Each .npy file must contain a 1-D array of orbital energies in Hartree,
matching the two generators this project already uses:

  * fe2s210o10e_for_qsense.py  ->  writes '<tag>_10e10o_mo_energy.npy'
        orbene = mycas.mo_energy[active]   (CASSCF orbital energies,
        NATIVE order -- i.e. NOT sorted by energy; see the long
        "ORBITAL ORDERING" comment at the top of that script).

  * optimize_symmetries.py     ->  writes whatever path is passed to
        --orbene_npy
        np.diag(fock_rot).real   (generalized-Fock diagonal in the
        rotated orbital basis; order = the rotation's own orbital order).

This script does NOT know which orbitals are occupied, doubly occupied,
singly occupied (and with which spin), or empty -- that information is not
in the .npy file. You MUST supply it explicitly via --occ1/--occ2 (see
below). Getting this wrong will not corrupt any physics (this script only
draws a picture, it never touches a Hamiltonian), but it WILL corrupt the
diagram's meaning, so double check it against the CASSCF/UHF calculation
that produced the orbitals (e.g. mycas.mo_occ, or the alpha/beta density
matrices in optimize_symmetries.py's ANALYZE_GROUND_STATE block).

Sorting: unlike the .npy/FCIDUMP/pickle triple in fe2s210o10e_for_qsense.py
(where a sort must be applied consistently to orbene AND obt AND tbt or the
Hamiltonian is silently corrupted -- see that script's header comment),
sorting here is safe: this script only ever reorders (energy, occupation)
pairs *together* for display, and never writes back to any Hamiltonian
artifact.

OCCUPATION CODE VOCABULARY (one code per orbital, same order as the .npy)
  '2'   doubly occupied            (two arrows, opposite spin, black)
  'a'   singly occupied, alpha     (one up-arrow)
  'b'   singly occupied, beta      (one down-arrow)
  'u'   singly occupied, unspecified spin (one up-arrow, generic color)
  '0'   empty / virtual            (no arrow)

Optional --group1/--group2 lets you tag orbitals that should be drawn on
the same side of a near-degenerate manifold (e.g. "all Fe_L 3d" vs.
"all Fe_R 3d"), overriding the default left-to-right fill order within a
detected degenerate cluster.

EXAMPLE
-------
python make_mo_diagram.py \\
    --e1 n2_10o10e_mo_energy.npy \\
    --occ1 2,2,2,2,2,0,0,0,0,0 \\
    --label1 "N$_2$ (10e,\\,10o)" \\
    --e2 fe2s2_10e10o_mo_energy.npy \\
    --occ2 a,a,a,a,a,b,b,b,b,b \\
    --group2 L,L,L,L,L,R,R,R,R,R \\
    --label2 "\$[\\text{2Fe--2S}]\$ (10e,\\,10o)" \\
    --unit eV \\
    --output mo_comparison_datadriven.tex

The script prints the same content to stdout and writes it to --output.
"""

import argparse
import sys
import numpy as np

HARTREE_TO_EV = 27.211386245988  # CODATA 2018, matches pyscf.data.nist.HARTREE2EV

# Wong (2011, Nature Methods) colorblind-safe palette -- keep consistent with
# STYLE_GUIDE_MATPLOTLIB.md so this figure matches the matplotlib figures.
CB_BLUE   = "0072B2"
CB_ORANGE = "E69F00"
CB_VERMIL = "D55E00"
CB_SKY    = "56B4E9"

# group tag -> (tikz color NAME, hex code without '#'). The hex codes are
# \definecolor'd once at the top of the tikzpicture (see build_figure) and
# referenced by name in the level/arrow draws -- TikZ's `draw=<key>` option
# cannot take an inline `[HTML]{...}` model, only a defined color name.
GROUP_COLORS = {
    None: ("moDefaultColor", "404040"),
    "L":  ("moGroupLColor", CB_VERMIL),
    "R":  ("moGroupRColor", CB_SKY),
}

OCC_LABELS = {
    "2": "doubly occupied",
    "a": "singly occupied (alpha)",
    "b": "singly occupied (beta)",
    "u": "singly occupied",
    "0": "empty",
}


# --------------------------------------------------------------------------
# Data loading / validation
# --------------------------------------------------------------------------
def load_energies(path, unit):
    arr = np.load(path)
    arr = np.asarray(arr, dtype=float).ravel()
    if unit == "eV":
        arr = arr * HARTREE_TO_EV
    elif unit != "hartree":
        raise ValueError(f"unknown --unit {unit!r}")
    return arr


def parse_occ(occ_str, n, label):
    codes = [c.strip() for c in occ_str.split(",")]
    if len(codes) != n:
        raise ValueError(
            f"--occ{label} has {len(codes)} entries but the energy array "
            f"has {n} orbitals -- these must match one-to-one, in the same "
            f"order as the .npy file."
        )
    bad = sorted(set(codes) - set(OCC_LABELS))
    if bad:
        raise ValueError(
            f"--occ{label} contains unrecognized code(s) {bad}; allowed "
            f"codes are {sorted(OCC_LABELS)}"
        )
    return codes


def parse_groups(group_str, n, label):
    if group_str is None:
        return [None] * n
    groups = [g.strip() or None for g in group_str.split(",")]
    if len(groups) != n:
        raise ValueError(
            f"--group{label} has {len(groups)} entries but the energy "
            f"array has {n} orbitals."
        )
    return groups


# --------------------------------------------------------------------------
# Degenerate-manifold clustering
# --------------------------------------------------------------------------
def cluster_by_energy(energies, tol):
    """Group orbital indices (already sorted by energy) into clusters where
    consecutive energies differ by less than `tol`. Transitive: A close to B
    and B close to C puts A, B, C in one cluster even if A and C are not
    themselves within tol."""
    order = np.argsort(energies)
    clusters = []
    current = [order[0]]
    for idx in order[1:]:
        if energies[idx] - energies[current[-1]] < tol:
            current.append(idx)
        else:
            clusters.append(current)
            current = [idx]
    clusters.append(current)
    return clusters


def assign_x_slots(cluster, groups, level_half_width):
    """Return {orbital_index: (x_lo, x_hi)} segment endpoints (in local
    level-width units, i.e. -level_half_width..+level_half_width) for the
    orbitals in one degenerate cluster, ordered by group tag if given."""
    ordered = sorted(cluster, key=lambda i: (groups[i] is None, groups[i], i))
    n = len(ordered)
    width = 2 * level_half_width
    slots = {}
    for k, idx in enumerate(ordered):
        x_lo = -level_half_width + k * width / n
        x_hi = -level_half_width + (k + 1) * width / n
        pad = 0.06 * width / n
        slots[idx] = (round(x_lo + pad, 3), round(x_hi - pad, 3))
    return slots


# --------------------------------------------------------------------------
# TikZ rendering for one panel
# --------------------------------------------------------------------------
def render_panel(x0, energies, codes, groups, label, unit, tol,
                  y0, y1, show_values, value_decimals, level_half_width):
    n = len(energies)
    emin, emax = energies.min(), energies.max()
    espan = emax - emin if emax > emin else 1.0
    pad = 0.08 * espan

    def y_of(e):
        return y0 + (y1 - y0) * (e - (emin - pad)) / (espan + 2 * pad)

    clusters = cluster_by_energy(energies, tol)
    used_colors = {GROUP_COLORS.get(g, GROUP_COLORS[None]) for g in groups}

    lines = []
    lines.append(f"% ---- panel: {label} ----")
    lines.append(rf"\node[font=\normalsize\bfseries] at ({x0}, {y1 + 0.6}) {{{label}}};")
    lines.append(
        rf"\draw[->] ({x0 - level_half_width - 1.0}, {y0 - 0.4}) -- "
        rf"({x0 - level_half_width - 1.0}, {y1 + 0.3}) "
        rf"node[above] {{\footnotesize$E$ ({unit})}};"
    )

    for cluster in clusters:
        slots = assign_x_slots(cluster, groups, level_half_width)
        for idx in cluster:
            e = energies[idx]
            code = codes[idx]
            grp = groups[idx]
            x_lo, x_hi = slots[idx]
            y = y_of(e)
            color_name, _ = GROUP_COLORS.get(grp, GROUP_COLORS[None])
            lines.append(
                rf"\draw[thick, draw={color_name}] ({x0 + x_lo}, {y:.3f}) -- "
                rf"({x0 + x_hi}, {y:.3f});"
            )
            x_mid = x0 + 0.5 * (x_lo + x_hi)
            if code == "2":
                lines.append(
                    rf"\draw[-{{Stealth[length=3.5pt,width=2.5pt]}}] "
                    rf"({x_mid - 0.12}, {y - 0.15:.3f}) -- ({x_mid - 0.12}, {y + 0.15:.3f});"
                )
                lines.append(
                    rf"\draw[-{{Stealth[length=3.5pt,width=2.5pt]}}] "
                    rf"({x_mid + 0.12}, {y + 0.15:.3f}) -- ({x_mid + 0.12}, {y - 0.15:.3f});"
                )
            elif code in ("a", "u"):
                lines.append(
                    rf"\draw[-{{Stealth[length=3.5pt,width=2.5pt]}}, draw={color_name}] "
                    rf"({x_mid}, {y - 0.15:.3f}) -- ({x_mid}, {y + 0.15:.3f});"
                )
            elif code == "b":
                lines.append(
                    rf"\draw[-{{Stealth[length=3.5pt,width=2.5pt]}}, draw={color_name}] "
                    rf"({x_mid}, {y + 0.15:.3f}) -- ({x_mid}, {y - 0.15:.3f});"
                )
            # code == '0': no arrow

            if show_values:
                lines.append(
                    rf"\node[anchor=west, font=\tiny, gray!70] at "
                    rf"({x0 + level_half_width + 0.15}, {y:.3f}) "
                    rf"{{{e:.{value_decimals}f}}};"
                )

    # HOMO / LUMO gap: only if there is at least one occupied ('2','a','b','u')
    # AND one empty ('0') orbital -- i.e. do not fabricate a gap that is not
    # present in the occupation data (e.g. an all-singly-occupied space).
    occ_idx = [i for i, c in enumerate(codes) if c != "0"]
    virt_idx = [i for i, c in enumerate(codes) if c == "0"]
    if occ_idx and virt_idx:
        homo_e = max(energies[i] for i in occ_idx)
        lumo_e = min(energies[i] for i in virt_idx)
        if lumo_e > homo_e:
            y_h, y_l = y_of(homo_e), y_of(lumo_e)
            gap = lumo_e - homo_e
            lines.append(
                rf"\draw[<->, gray!50, thin] "
                rf"({x0 - level_half_width - 0.3}, {y_h + 0.05:.3f}) -- "
                rf"({x0 - level_half_width - 0.3}, {y_l - 0.05:.3f}) "
                rf"node[midway, left, font=\tiny, gray!60] "
                rf"{{$\Delta={gap:.{value_decimals}f}$ {unit}}};"
            )

    return "\n".join(lines), used_colors


# --------------------------------------------------------------------------
# Full figure assembly
# --------------------------------------------------------------------------
def build_figure(e1, c1, g1, label1, e2, c2, g2, label2, unit, tol,
                  show_values, value_decimals, caption, fig_label):
    y0, y1 = 0.0, 6.5
    level_half_width = 1.1
    x1 = 0.0
    x2 = x1 + 2 * level_half_width + 4.0  # panel separation

    panel1, colors1 = render_panel(x1, e1, c1, g1, label1, unit, tol,
                                    y0, y1, show_values, value_decimals, level_half_width)
    panel2, colors2 = render_panel(x2, e2, c2, g2, label2, unit, tol,
                                    y0, y1, show_values, value_decimals, level_half_width)

    color_defs = sorted(colors1 | colors2)  # (name, hex) pairs, de-duplicated
    definecolor_lines = [
        rf"\definecolor{{{name}}}{{HTML}}{{{hexcode}}}" for name, hexcode in color_defs
    ]

    divider_x = 0.5 * (x1 + level_half_width + x2 - level_half_width)

    body = "\n".join([
        r"% ─── Data-driven MO comparison figure ─────────────────────────",
        r"% Requires in the preamble:",
        r"%   \usepackage{tikz}",
        r"%   \usetikzlibrary{arrows.meta}",
        r"\begin{figure}[ht!]",
        r"\centering",
        *definecolor_lines,
        r"\begin{tikzpicture}[font=\small]",
        panel1,
        "",
        panel2,
        "",
        rf"\draw[gray!30, dashed] ({divider_x}, {y0 - 0.6}) -- ({divider_x}, {y1 + 1.2});",
        r"\end{tikzpicture}",
        rf"\caption{{{caption}}}",
        rf"\label{{{fig_label}}}",
        r"\end{figure}",
    ])
    return body


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--e1", required=True, help="path to system-1 .npy orbital energies")
    p.add_argument("--occ1", required=True, help="comma-separated occupation codes for system 1 (see codes above)")
    p.add_argument("--group1", default=None, help="optional comma-separated group tags for system 1 (e.g. L/R)")
    p.add_argument("--label1", default="System 1", help="panel title for system 1 (LaTeX)")

    p.add_argument("--e2", required=True, help="path to system-2 .npy orbital energies")
    p.add_argument("--occ2", required=True, help="comma-separated occupation codes for system 2")
    p.add_argument("--group2", default=None, help="optional comma-separated group tags for system 2")
    p.add_argument("--label2", default="System 2", help="panel title for system 2 (LaTeX)")

    p.add_argument("--unit", choices=["eV", "hartree"], default="eV",
                    help="energy unit for the diagram axis (input .npy is assumed to be in Hartree)")
    p.add_argument("--degeneracy-tol", type=float, default=None,
                    help="energy difference below which two orbitals are drawn as a degenerate "
                         "manifold, in --unit units. Default: 0.02 (eV) or 0.02/27.211 (hartree)")
    p.add_argument("--show-values", action="store_true",
                    help="annotate each level with its numeric energy")
    p.add_argument("--value-decimals", type=int, default=2)
    p.add_argument("--caption", default="[AUTHOR: write the figure caption -- describe what "
                                         "the orbital energies/occupations represent, the method "
                                         "and active space used to generate them, and what the "
                                         "reader should take away from comparing the two panels.]")
    p.add_argument("--fig-label", default="fig:mo_comparison_datadriven")
    p.add_argument("--output", default="mo_comparison_datadriven.tex")

    args = p.parse_args(argv)

    tol = args.degeneracy_tol
    if tol is None:
        tol = 0.02 if args.unit == "eV" else 0.02 / HARTREE_TO_EV

    e1 = load_energies(args.e1, args.unit)
    e2 = load_energies(args.e2, args.unit)
    c1 = parse_occ(args.occ1, len(e1), "1")
    c2 = parse_occ(args.occ2, len(e2), "2")
    g1 = parse_groups(args.group1, len(e1), "1")
    g2 = parse_groups(args.group2, len(e2), "2")

    # Sanity check: electrons implied by occupation codes vs. array length is
    # NOT validated against any external electron count, because this script
    # has no access to nelec_act from the generating scripts. The caller is
    # responsible for making sure --occ1/--occ2 match the calculation.
    n_elec_1 = sum(2 if c == "2" else 1 if c in "ab" or c == "u" else 0 for c in c1)
    n_elec_2 = sum(2 if c == "2" else 1 if c in "ab" or c == "u" else 0 for c in c2)
    print(f"[info] system 1: {len(e1)} orbitals, {n_elec_1} electrons implied by --occ1",
          file=sys.stderr)
    print(f"[info] system 2: {len(e2)} orbitals, {n_elec_2} electrons implied by --occ2",
          file=sys.stderr)

    tex = build_figure(
        e1, c1, g1, args.label1,
        e2, c2, g2, args.label2,
        args.unit, tol,
        args.show_values, args.value_decimals,
        args.caption, args.fig_label,
    )

    with open(args.output, "w") as f:
        f.write(tex + "\n")

    print(tex)
    print(f"\n% [info] written to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
