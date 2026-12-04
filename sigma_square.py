import sys
import numpy as np
from math import isqrt, gcd


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def squarefree_parts(n):
    sf = np.arange(n + 1, dtype=np.int64)
    sf[0] = 1
    for p in primes_upto(isqrt(n) + 1):
        p = int(p)
        m = p * p
        while m <= n:
            sf[m::m] //= p * p
            m *= p * p
    return sf


SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in SMALL:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sqfree_part(m, small_primes):
    res = 1
    for p in small_primes:
        if p * p * p > m:
            break
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            if e & 1:
                res *= p
    if m > 1:
        r = isqrt(m)
        if r * r != m:
            res *= m
    return res


def enumerate_sigma_squares(X):
    root = isqrt(X) + 2
    primes = [int(p) for p in primes_upto(root)]
    sf = squarefree_parts(root + 1)
    trial = [int(p) for p in primes_upto(int(round((2 * X) ** (1 / 3))) + 3)]
    cache = {}
    found = [1]
    nodes = 0
    tcalls = 0

    def sp(q, e):
        if e == 1:
            return int(sf[q + 1])
        k = (q, e)
        v = cache.get(k)
        if v is None:
            v = sqfree_part((q ** (e + 1) - 1) // (q - 1), trial)
            cache[k] = v
        return v

    def dfs(a, last, s, start):
        nonlocal nodes, tcalls
        nodes += 1
        hi = X // a
        if s <= hi + 1:
            tmin = isqrt((last + 1) // s)
            while s * tmin * tmin - 1 <= last:
                tmin += 1
            tmax = isqrt((hi + 1) // s)
            for t in range(max(tmin, 1), tmax + 1):
                tcalls += 1
                p = s * t * t - 1
                if p > last and is_prime(p):
                    found.append(a * p)
        i = start
        np_ = len(primes)
        while i < np_:
            q = primes[i]
            if a * q * q > X:
                break
            c = a * q
            e = 1
            while c <= X:
                sc = s * sp(q, e)
                g = gcd(s, sp(q, e))
                sc = sc // (g * g)
                if e >= 2 and sc == 1:
                    found.append(c)
                if c * (q + 1) <= X:
                    dfs(c, q, sc, i + 1)
                c *= q
                e += 1
            i += 1

    sys.setrecursionlimit(10000)
    dfs(1, 1, 1, 0)
    found.sort()
    return found, nodes, tcalls


def sieve_baseline(X, seg=1 << 22):
    root = isqrt(X) + 1
    primes = [int(p) for p in primes_upto(root)]
    out = []
    lo = 1
    while lo <= X:
        hi = min(X, lo + seg - 1)
        n = np.arange(lo, hi + 1, dtype=np.int64)
        rem = n.copy()
        sig = np.ones(n.shape[0], dtype=np.int64)
        for p in primes:
            if p > hi:
                break
            start = (-lo) % p
            if start >= n.shape[0]:
                continue
            idx = np.arange(start, n.shape[0], p)
            pk = np.ones(idx.shape[0], dtype=np.int64)
            term = np.ones(idx.shape[0], dtype=np.int64)
            r = rem[idx]
            while True:
                m = (r % p == 0)
                if not m.any():
                    break
                r = np.where(m, r // p, r)
                pk = np.where(m, pk * p, pk)
                term = np.where(m, term + pk, term)
            rem[idx] = r
            sig[idx] *= term
        big = rem > 1
        sig[big] *= rem[big] + 1
        sq = np.sqrt(sig.astype(np.float64)).astype(np.int64)
        ok = (sq * sq == sig) | ((sq + 1) * (sq + 1) == sig)
        out.extend((n[ok]).tolist())
        lo = hi + 1
    return out


if __name__ == "__main__":
    import time
    X = int(float(sys.argv[1]))
    t = time.time()
    f, nodes, tc = enumerate_sigma_squares(X)
    print(X, len(f), nodes, tc, round(time.time() - t, 2))
