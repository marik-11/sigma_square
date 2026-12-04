import sys
from math import isqrt
from sympy import factorint, isprime
import numpy as np


def small_primes(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(p) for p in np.nonzero(s)[0]]


def local_value(kind, q, e):
    if kind == "sigma":
        return sum(q ** i for i in range(e + 1))
    return q ** (e - 1) * (q - 1)


def merge(state, fac, k):
    out = dict(state)
    for r, v in fac.items():
        w = (out.get(r, 0) + v) % k
        if w:
            out[r] = w
        else:
            out.pop(r, None)
    return out


def cofactor(state, k):
    c = 1
    for r, v in state.items():
        c *= r ** ((-v) % k)
    return c


def enumerate_power_values(X, kind="sigma", k=2):
    primes = small_primes(isqrt(X) + 2)
    cache = {}
    found = [1]

    def fac(q, e):
        key = (q, e)
        v = cache.get(key)
        if v is None:
            v = {r: x % k for r, x in factorint(local_value(kind, q, e)).items() if x % k}
            cache[key] = v
        return v

    shift = 1 if kind == "sigma" else -1

    def dfs(a, last, state, start):
        hi = X // a
        c = cofactor(state, k)
        if c <= hi + 1:
            t = 1
            while True:
                m = c * t ** k
                p = m - shift
                if p > hi:
                    break
                if p > last and isprime(p):
                    found.append(a * p)
                t += 1
        i = start
        while i < len(primes):
            q = primes[i]
            if a * q * q > X:
                break
            cc = a * q
            e = 1
            while cc <= X:
                st = merge(state, fac(q, e), k)
                if e >= 2 and not st:
                    found.append(cc)
                if cc * (q + 1) <= X:
                    dfs(cc, q, st, i + 1)
                cc *= q
                e += 1
            i += 1

    dfs(1, 1, {}, 0)
    found.sort()
    return found


def brute(X, kind="sigma", k=2):
    f = np.zeros(X + 1, dtype=np.int64)
    if kind == "sigma":
        f = np.zeros(X + 1, dtype=np.int64)
        for d in range(1, X + 1):
            f[d::d] += d
    else:
        f = np.arange(X + 1, dtype=np.int64)
        for p in small_primes(X):
            f[p::p] -= f[p::p] // p
    out = []
    for n in range(1, X + 1):
        v = int(f[n])
        r = round(v ** (1.0 / k))
        if any((r + d) ** k == v for d in (-1, 0, 1)):
            out.append(n)
    return out


if __name__ == "__main__":
    kind = sys.argv[1]
    k = int(sys.argv[2])
    X = int(float(sys.argv[3]))
    r = enumerate_power_values(X, kind, k)
    print(kind, k, X, len(r), r[:15])
