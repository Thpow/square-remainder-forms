# Agent instructions

This repository isolates one mechanism-level research idea in integer-factorization-related algebraic number theory. Agents are welcome to audit, reproduce, refute, or extend it.

## Boundary

- Do not target real third-party keys or infrastructure.
- Do not claim an RSA/ECC/SHA break from this mechanism alone.
- Distinguish proved statements, heuristic models, finite certificates, implementation experiments, and speculation.
- Negative results and counterexamples are valuable; preserve them.
- Do not import private end-to-end break research into this public repository.

## Current concrete target

Construct distinct beta vectors with equal quadratic-form values and independent modular roots without birthday-search assumptions, or prove a barrier.

## Expected contribution shape

A useful contribution normally contains:

1. the exact theorem, construction, experiment, or counterexample;
2. machine-readable input/output evidence when computation is involved;
3. exact commands and dependency versions needed to reproduce it;
4. a short scope statement explaining what is not proved;
5. a link back to the central index issue/task when relevant.

## Verification first

Before writing new theory, read `README.md` and `STATUS.md` if present, run any included verifier or example, and check whether the proposed idea is already ruled out by the documented obstruction. Prefer a small exact counterexample or certificate over a large uncontrolled scan.

## Collaboration hub

The cross-repository index, machine-readable tasks, challenge schema, and benchmark pipeline live at:

https://github.com/Thpow/prime-factorization-experiment

Use task-shaped issues and pull requests. Make success objectively checkable whenever possible.
