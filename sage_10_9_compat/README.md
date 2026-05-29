SageMath 10.x compatibility workspace
=====================================

This directory marks the compatibility update work for recent SageMath 10.x
environments. The notebook should not depend on a version-specific kernel name;
it can run with a standard SageMath kernel or with Python launched from a
SageMath installation.

Canonical files updated in the repository root:

- `cluster_modular_group.sage`
- `Manual.ipynb`

Terminology checked from "Algebraic entropy of sign-stable mutation loops":

- A mutation loop is represented by a mutation sequence, optionally followed by
  a permutation, that preserves the exchange matrix up to that permutation.
- Tropical cluster X- and A-transformations are piecewise-linear maps whose
  linear pieces are tracked by presentation matrices.
- A sign fan decomposes the tropical X-space into cones on which a mutation
  sequence has a fixed tropical sign sequence.
- Sign stability means that the tropical sign sequence of iterated orbits
  eventually stabilizes to a common stable sign on the chosen cone or set.
- For sign-stable loops, the stable presentation matrix gives the cluster
  stretch factor via its spectral radius; this controls the algebraic entropy
  statements in the paper.
