# Orthogonal exact collisions and root locking

Exact equal-value collisions in the square-remainder quadratic form can be constructed without birthday search. If `v` is obtained from `u` by a rational orthogonal transformation of the integral quadratic form `L`, denominator clearing gives integral vectors whose values differ only by a square factor. Hence `L(u)L(v)` is automatically a square. Rational reflections

```text
R_a(u) = u - B(u,a) L(a)^(-1) a
```

already suffice experimentally.

The important new obstruction is that these exact collisions appear structurally unable to produce mixed CRT signs. Modulo a prime divisor `r` of squarefree `N`, the square-remainder form degenerates to a rank-one form

```text
L(x) = m ell(x)^2 mod r,     ell(x)=x(m).
```

For a rational orthogonal transformation with good reduction at `r`, its action on the nondegenerate one-dimensional quotient is only a sign. Reflection vectors may be cleared to integral vectors, and their norms reduce to `m` times a square modulo every prime divisor of `N`. Thus the relevant spinor/sign data collapse to the same squareclass at all factors. Under regular good-reduction hypotheses, exact orthogonal collisions are globally same-root or globally opposite-root rather than CRT-mixed.

Bad reduction at exactly one hidden prime could evade this lock, but such an accident already exposes that factor through a gcd with the denominator/norm controlling the bad reduction. The exact collision is therefore not amplifying hidden-factor entropy.

## Finite evidence

`probe_orthogonal_collision_lock.py` produces 500 independent exact rational-reflection collisions in a 56-bit degree-27 fixture. All 500 have square value ratios; 330 are globally same-root, 170 globally opposite-root, and zero are mixed. See `orthogonal-collision-lock.json`.

## Consequence

Exact equal-value collisions eliminate birthday search but do not suffice for factoring. Useful work should focus on:

- near-collisions whose nonzero error terms carry independent quotient noise;
- controlled bad reduction without circular factor leakage;
- a proof or counterexample for the spinor-lock statement outside regular reduction;
- orthogonal-orbit arithmetic that creates many cheap near-neighbors rather than exact collisions.

This is a mechanism-level negative result, not a universal impossibility theorem and not a cryptographic break.
