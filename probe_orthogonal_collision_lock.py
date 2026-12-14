import json
import math
import random
from fractions import Fraction
from pathlib import Path

from sympy import integer_nthroot, nextprime

import probe_indefinite_lll_square_forms as pr


def primitive(v):
    g = 0
    for x in v:
        g = math.gcd(g, abs(int(x)))
    out = [int(x) // g for x in v]
    for x in out:
        if x:
            if x < 0:
                out = [-y for y in out]
            break
    return out


def square_rational_ratio(a, b):
    if a == 0 or b == 0 or (a < 0) != (b < 0):
        return False
    x = Fraction(abs(a), abs(b))
    rn, okn = integer_nthroot(x.numerator, 2)
    rd, okd = integer_nthroot(x.denominator, 2)
    return bool(okn and okd and rn * rn == x.numerator and rd * rd == x.denominator)


def probe(bits=56, n=27, dimension=8, seed=999, trials=500):
    rng = random.Random(seed)
    p = nextprime(rng.randrange(2 ** (bits // 2 - 1), 2 ** (bits // 2)))
    qprime = nextprime(p + 1000)
    N = p * qprime
    m, k, coeffs = pr.monic_multiple(N, n)
    M = pr.form_matrix(coeffs, m)
    inds = list(range(n - dimension, n))
    G = [[int(2 * M[i, j]) for j in inds] for i in inds]

    def qform(v):
        return sum(v[i] * G[i][j] * v[j] for i in range(dimension) for j in range(dimension)) // 2

    def bilinear(u, v):
        return sum(u[i] * G[i][j] * v[j] for i in range(dimension) for j in range(dimension))

    def beta_value(v):
        beta = [0] * n
        for index, value in zip(inds, v):
            beta[index] = value
        return sum(beta[i] * m**i for i in range(n)) % N

    rr = random.Random(123)
    counts = {"same_root": 0, "opposite_root": 0, "mixed_hit": 0, "trivial": 0, "skipped": 0}
    examples = []
    square_ratio_count = 0
    tested = 0
    for iteration in range(trials):
        u0 = [rr.randrange(-3, 4) for _ in range(dimension)]
        a = [rr.randrange(-3, 4) for _ in range(dimension)]
        if not any(u0) or not any(a):
            counts["skipped"] += 1
            continue
        qa = qform(a)
        if qa == 0:
            counts["skipped"] += 1
            continue
        coefficient = Fraction(bilinear(u0, a), qa)
        reflected = [Fraction(x) - coefficient * y for x, y in zip(u0, a)]
        denominator = 1
        for x in reflected:
            denominator = denominator * x.denominator // math.gcd(denominator, x.denominator)
        v0 = [int(x * denominator) for x in reflected]
        u = primitive(u0)
        v = primitive(v0)
        qu = qform(u)
        qv = qform(v)
        if qu == 0 or qv == 0 or not square_rational_ratio(qu, qv):
            counts["skipped"] += 1
            continue
        square_ratio_count += 1
        product = qu * qv
        if product < 0:
            counts["skipped"] += 1
            continue
        root, is_square = integer_nthroot(product, 2)
        if not is_square:
            counts["skipped"] += 1
            continue
        gamma = m * beta_value(u) * beta_value(v) % N
        minus = math.gcd((root % N - gamma) % N, N)
        plus = math.gcd((root % N + gamma) % N, N)
        tested += 1
        if 1 < minus < N or 1 < plus < N:
            counts["mixed_hit"] += 1
            if len(examples) < 3:
                examples.append({"iteration": iteration, "minus_gcd": str(minus), "plus_gcd": str(plus)})
        elif minus == N:
            counts["same_root"] += 1
        elif plus == N:
            counts["opposite_root"] += 1
        else:
            counts["trivial"] += 1

    return {
        "input_bits": bits,
        "degree": n,
        "support_dimension": dimension,
        "trials": trials,
        "tested_exact_reflection_collisions": tested,
        "square_ratio_count": square_ratio_count,
        "N": str(N),
        "factor_p": str(p),
        "factor_q": str(qprime),
        "m": m,
        "k": k,
        "counts": counts,
        "mixed_examples": examples,
    }


if __name__ == "__main__":
    result = probe()
    path = Path(__file__).resolve().parents[1] / "evidence" / "orthogonal-collision-lock.json"
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))
