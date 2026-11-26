"""sqdlab: configuration-driven sweep orchestration and analysis for adaptive QSENSE-SQD.

One study TOML (``studies/*.toml``) describes a system family: its Hamiltonians and
orbital frames, the sweep directories to analyze, the UCJ-SQD baselines, and the sweeps
it can launch. Entry points: ``python -m sqdlab.sweep <study.toml> <experiment>`` and
``python -m sqdlab.report <study.toml>``.
"""
