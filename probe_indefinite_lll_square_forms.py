import itertools
import json
import math
import multiprocessing as mp
import random
import re
import subprocess
import urllib.request
from pathlib import Path

import sympy as sp
from sympy import factorint, integer_nthroot, nextprime

QFSOLVE_URL = "https://pari.math.u-bordeaux.fr/Events/IHP2004/Denis.Simon/qfsolve.gp"


def monic_multiple(N, n, kmax=500):
    m0 = max(2, int(N ** (1 / n)))
    for m in range(max(2, m0 - 5), m0 + 6):
        for k in range(1, kmax + 1):
            if m**n <= k * N < 2 * m**n:
                digits = []
                z = k * N
                for _ in range(n + 1):
                    digits.append(z % m)
                    z //= m
                if z == 0:
                    return m, k, list(reversed(digits))


def red_eval(beta, coeffs, m):
    n = len(coeffs) - 1
    sq = [0] * (2 * n - 1)
    for i, x in enumerate(beta):
        for j, y in enumerate(beta):
            sq[i + j] += x * y
    co = [0] + sq
    co += [0] * (2 * n - len(co))
    for deg in range(2 * n - 1, n - 1, -1):
        cf = co[deg]
        if cf:
            co[deg] = 0
            shift = deg - n
            for j in range(1, n + 1):
                co[shift + n - j] -= cf * coeffs[j]
    return co[:n], sum(co[i] * m**i for i in range(n))


def form_matrix(coeffs, m):
    n = len(coeffs) - 1
    M = sp.zeros(n)

    def L(beta):
        return int(red_eval(tuple(int(x) for x in beta), coeffs, m)[1])

    for i in range(n):
        e = [0] * n
        e[i] = 1
        M[i, i] = L(e)
    for i in range(n):
        for j in range(i + 1, n):
            e = [0] * n
            e[i] = e[j] = 1
            M[i, j] = M[j, i] = sp.Rational(L(e) - M[i, i] - M[j, j], 2)
    return M


def ensure_indefinite_lll(cache):
    cache = Path(cache)
    if cache.exists():
        return cache
    source = urllib.request.urlopen(QFSOLVE_URL, timeout=30).read().decode()
    start = source.index("{QfbReduce")
    end = source.index("{kermodp")
    cache.write_text(source[start:end])
    return cache


def indefinite_lll_columns(G, script_path):
    d = len(G)
    rows = [",".join(str(G[i][j]) for j in range(d)) for i in range(d)]
    gp = (
        'DEBUGLEVEL=0;read("%s")\n'
        "G=[%s];\n"
        "R=IndefiniteLLL(G,1);\n"
        'if(type(R)=="t_COL",print("ISO",R),H=R[2];'
        'for(j=1,length(G),print("COL",H[,j])));\nquit\n'
    ) % (script_path, ";".join(rows))
    job = Path("/tmp/devin_indefinite_lll_job.gp")
    job.write_text(gp)
    proc = subprocess.run(
        ["gp", "-q", "-f", str(job)],
        capture_output=True,
        text=True,
        timeout=180,
        check=False,
    )
    out = proc.stdout.replace("\n", "")
    columns = []
    for match in re.finditer(r"COL\[([^\]]+)\]~", out):
        columns.append([int(x.strip()) for x in match.group(1).split(",")])
    return "ISO" in out, columns


def primitive_key(beta):
    g = 0
    for x in beta:
        g = math.gcd(g, abs(int(x)))
    if not g:
        return tuple(beta)
    out = tuple(int(x) // g for x in beta)
    for x in out:
        if x:
            if x < 0:
                out = tuple(-y for y in out)
            break
    return out


def factor_value(item):
    z, beta = item
    return z, beta, factorint(abs(z))


def gf2(rows):
    cols = sorted(set().union(*(r["cols"] for r in rows)), key=repr)
    index = {c: i for i, c in enumerate(cols)}
    basis = {}
    out = []
    for i, row in enumerate(rows):
        vector = sum(1 << index[c] for c in row["cols"])
        combination = 1 << i
        while vector:
            pivot = vector.bit_length() - 1
            if pivot in basis:
                vector ^= basis[pivot][0]
                combination ^= basis[pivot][1]
            else:
                basis[pivot] = (vector, combination)
                break
        if vector == 0:
            out.append(combination)
    return out

def classify(rows, dependencies, N, m, limit=1000):
    checks = same = opposite = hits = 0
    for comb in dependencies[:limit]:
        inds = [i for i in range(len(rows)) if comb >> i & 1]
        if len(inds) % 2 or not inds:
            continue
        product = 1
        for i in inds:
            product *= rows[i]["L"]
        if product < 0:
            continue
        root, ok = integer_nthroot(product, 2)
        if not ok:
            continue
        gamma = pow(m, len(inds) // 2, N)
        for i in inds:
            gamma = gamma * rows[i]["be"] % N
        minus = math.gcd((root % N - gamma) % N, N)
        plus = math.gcd((root % N + gamma) % N, N)
        checks += 1
        if minus == N:
            same += 1
        elif plus == N:
            opposite += 1
        elif 1 < minus < N or 1 < plus < N:
            hits += 1
    return checks, same, opposite, hits


def probe(bits, n, support, bound, radius, seed):
    rng = random.Random(seed)
    p = nextprime(rng.randrange(2 ** (bits // 2 - 1), 2 ** (bits // 2)))
    q = nextprime(p + 1000)
    N = p * q
    monic = monic_multiple(N, n)
    if monic is None:
        return {"input_bits": bits, "degree": n, "error": "no monic multiple"}
    m, k, coeffs = monic
    M = form_matrix(coeffs, m)
    lo, hi = support
    inds = list(range(lo, hi + 1))
    submatrix = [[2 * M[i, j] for j in inds] for i in inds]
    script = ensure_indefinite_lll("/tmp/devin_illl_only.gp")
    isotropic, columns = indefinite_lll_columns(submatrix, script)
    basis = []
    for col in columns:
        beta = [0] * n
        for index, value in zip(inds, col):
            beta[index] = value
        basis.append(beta)

    values = []
    seen = set()
    for coefficients in itertools.product(range(-radius, radius + 1), repeat=len(basis)):
        if not any(coefficients):
            continue
        beta = tuple(
            sum(coefficients[j] * basis[j][i] for j in range(len(basis)))
            for i in range(n)
        )
        beta = primitive_key(beta)
        if beta in seen:
            continue
        seen.add(beta)
        _, value = red_eval(beta, coeffs, m)
        if value:
            values.append((value, beta))

    with mp.Pool(min(8, mp.cpu_count())) as pool:
        factored = pool.map(factor_value, values, chunksize=100)

    rows = []
    for value, beta, factorization in factored:
        if not factorization or max(factorization) > bound:
            continue
        cols = set()
        if value < 0:
            cols.add(-1)
        for prime, exponent in factorization.items():
            if exponent & 1:
                cols.add(prime)
        cols.add("count")
        beta_m = sum(beta[i] * m**i for i in range(n))
        rows.append({"L": value, "beta": beta, "cols": cols, "be": beta_m})

    dependencies = gf2(rows)
    checks, same, opposite, hits = classify(rows, dependencies, N, m)
    return {
        "input_bits": bits,
        "degree": n,
        "support": support,
        "smoothness_bound": bound,
        "combination_radius": radius,
        "N": str(N),
        "m": m,
        "k": k,
        "isotropic_return": isotropic,
        "basis_dimension": len(basis),
        "candidate_count": (2 * radius + 1) ** len(basis) - 1,
        "primitive_unique_values": len(values),
        "smooth_rows": len(rows),
        "dependencies": len(dependencies),
        "dependency_checks": checks,
        "same_root": same,
        "opposite_root": opposite,
        "mixed_root_hits": hits,
        "minimum_value_bits": min((abs(z).bit_length() for z, _ in values), default=None),
    }


if __name__ == "__main__":
    cases = [
        (32, 10, (4, 9), 100000, 2),
        (48, 16, (7, 13), 1000000, 2),
        (48, 18, (10, 17), 1000000, 2),
        (48, 20, (12, 19), 1000000, 2),
        (48, 24, (16, 23), 1000000, 2),
    ]
    print(json.dumps({"schema": "indefinite-lll-square-forms-v1", "results": [probe(*case, seed=999) for case in cases]}, indent=2))
