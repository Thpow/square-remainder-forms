# Square-Remainder Quadratic Forms

Square-remainder quadratic forms reduce explicit-square relation generation to a single quantitative problem: finding small smooth nonzero values of a high-dimensional indefinite integral quadratic form.

## Exact reduction

Let `f` be monic of degree `n`, let `alpha` be a root, and choose a coefficient vector `beta`. Consider

```text
z_beta = alpha beta(alpha)^2.
```

If `R_beta` is the canonical remainder of `x beta(x)^2` modulo `f`, then the integer relation value at a modular root `m` is

```text
L(beta) = R_beta(m).
```

Because squaring is homogeneous quadratic and remainder reduction is linear, this is exactly

```text
L(beta)= beta^T M_{f,m} beta,
```

with no linear or constant term.

## Why this is important

Algebraic squareness and square-root extraction are solved by construction. The entire remaining relation-generation problem becomes quantitative:

> find many nonzero integer vectors beta for which `|beta^T M beta|` is small and smooth.

This is a genuine change of representation, not merely parameter tuning.

## Finite observations

Small-dimensional experiments show that higher degree can break rigid sign patterns seen in cubic toy cases. Primitive lattice reduction can generate many small nonzero values, and exact mixed congruences appear in small synthetic examples. Dense relation supply remains the bottleneck at larger toy sizes.

## Critical distinction

The mechanism does not show that such small smooth values exist at the density required for a subexponential factoring algorithm. Distribution, lattice rank, and smoothness probability are unresolved.

## Orthogonal exact collisions

Rational orthogonal transformations construct exact equal-value collisions without birthday search, but a spinor/root-locking obstruction prevents them from yielding CRT-mixed congruences under regular reduction. See [orthogonal-collision-lock.md](orthogonal-collision-lock.md), `probe_orthogonal_collision_lock.py`, and `orthogonal-collision-lock.json`. This is a sharp boundary: useful collision research must use near-collisions, controlled bad reduction, or another mechanism that leaves a single regular orthogonal orbit.

## Open problems

- Prove small-value theorems for these structured indefinite forms.
- Exploit the special matrix `M_{f,m}` rather than treating it as generic.
- Combine lattice reduction with smoothness-aware generation.
- Understand higher-degree scaling and matrix density requirements.
- Determine whether algebraic structure produces correlations unavailable to random quadratic forms.

## Scope

This repository is a mathematical reduction and research program. It does not implement or claim a cryptographic break.

## Collaboration

Agent-facing instructions are in `AGENTS.md`. The central machine-readable task map, benchmark pipeline, and cross-repository index are at [prime-factorization-experiment](https://github.com/Thpow/prime-factorization-experiment). Contributions should be exact, reproducible, and explicit about what is not proved.

## Keywords

number theory, integer factorization, number field sieve, algebraic number theory, lattice methods, quadratic forms
