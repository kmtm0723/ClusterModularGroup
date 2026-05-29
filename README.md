# ClusterModularGroup

SageMath code for experimenting with mutation loops, sign fans, tropical
cluster transformations, and sign-stability phenomena in cluster modular
groups.

The main implementation is in `cluster_modular_group.sage`. The accompanying
notebook `Manual.ipynb` demonstrates the expected behavior of the classes and
helper methods.

## Repository Contents

- `cluster_modular_group.sage` - SageMath implementation of seed patterns,
  sign cones, sign fans, mutation loops, tropical transformations, fixed point
  searches, and sign-stability checks.
- `Manual.ipynb` - Worked examples and basic usage notes.
- `sage_10_9_compat/README.md` - Notes from the SageMath 10.x compatibility
  update work.

## Requirements

- SageMath 10.x
- Jupyter Notebook or VS Code using either a SageMath Jupyter kernel or the
  Python interpreter from a SageMath installation

The notebook does not depend on a version-specific kernel name such as
`SageMath 10.5` or `SageMath 10.9`. Its first code cell imports `sage.all` and
loads `cluster_modular_group.sage` through Sage's loader, so it can run with a
standard SageMath kernel or with Python launched from SageMath, for example
`sage -python`.

## Basic Usage

Open SageMath in this directory and load the implementation:

```sage
load('cluster_modular_group.sage')
```

For example:

```sage
B = matrix([
    [0, 2, -2],
    [-2, 0, 2],
    [2, -2, 0],
])

f = MutationLoop(B, [0, 1, 2, 0], [2, 0, 1])
f.fixed_points_in_x(True)
```

For a broader tour of the available methods, run all cells in `Manual.ipynb`.

## Notes

This code is intended for computational exploration. Some methods use numerical
linear algebra for compatibility with recent SageMath 10.x environments,
especially where exact PARI-backed eigenvalue computations can be fragile after
local SageMath package upgrades.

## Authorship

Original code and manual: Shunsuke Kano.

Compatibility updates and README revisions: Codex, 2026-05-29, based on the
original materials and the terminology used in "Algebraic entropy of
sign-stable mutation loops".
