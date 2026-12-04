#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned long long u64;
typedef __uint128_t u128;

static u64 X, count, nodes, titer, ptests;
static int *primes, np, *trial, nt;
static u64 *sf;
static char *sv;
static u64 root_g;
static unsigned *boff, *bprm;

static u64 isqrt64(u64 n) {
    u64 r = (u64)sqrtl((long double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

static u64 mulmod(u64 a, u64 b, u64 m) { return (u128)a * b % m; }

static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}

static u64 powmod32(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = r * a % m;
        a = a * a % m;
        e >>= 1;
    }
    return r;
}

static int is_prime(u64 n) {
    if (n < 2) return 0;
    if (n < 41) return n == 2 || n == 3 || n == 5 || n == 7 || n == 11 || n == 13 || n == 17 || n == 19 || n == 23 || n == 29 || n == 31 || n == 37;
    if (!(n & 1) || n % 3 == 0 || n % 5 == 0 || n % 7 == 0 || n % 11 == 0 || n % 13 == 0 ||
        n % 17 == 0 || n % 19 == 0 || n % 23 == 0 || n % 29 == 0 || n % 31 == 0 || n % 37 == 0)
        return 0;
    u64 d = n - 1;
    int r = __builtin_ctzll(d);
    d >>= r;
    if (n < 4294967296ULL) {
        static const u64 b3[] = {2, 7, 61};
        for (int i = 0; i < 3; i++) {
            u64 a = b3[i] % n;
            if (a == 0) continue;
            u64 x = powmod32(a, d, n);
            if (x == 1 || x == n - 1) continue;
            int ok = 0;
            for (int j = 1; j < r; j++) {
                x = x * x % n;
                if (x == n - 1) { ok = 1; break; }
            }
            if (!ok) return 0;
        }
        return 1;
    }
    static const u64 b7[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022ULL};
    for (int i = 0; i < 7; i++) {
        u64 a = b7[i] % n;
        if (a == 0) continue;
        u64 x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int j = 1; j < r; j++) {
            x = mulmod(x, x, n);
            if (x == n - 1) { ok = 1; break; }
        }
        if (!ok) return 0;
    }
    return 1;
}

static u64 sqfree_part(u64 m) {
    u64 res = 1;
    for (int i = 0; i < nt; i++) {
        u64 p = trial[i];
        if (p * p * p > m) break;
        if (m % p == 0) {
            int e = 0;
            while (m % p == 0) { m /= p; e++; }
            if (e & 1) res *= p;
        }
    }
    if (m > 1) {
        u64 r = isqrt64(m);
        if (r * r != m) res *= m;
    }
    return res;
}

static u64 gcd64(u64 a, u64 b) {
    while (b) { u64 t = a % b; a = b; b = t; }
    return a;
}

static u64 *sg2, *sg_hi;
static int ncube, maxe = 64;

static u64 power_sigma_part(u64 q, int e) {
    u64 sum = 0, pw = 1;
    for (int i = 0; i <= e; i++) { sum += pw; pw *= q; }
    return sqfree_part(sum);
}

static u64 local_part(int idx, u64 q, int e) {
    if (e == 1) return sf[q + 1];
    if (e == 2) return sg2[idx];
    return sg_hi[(u64)idx * maxe + e];
}

static u64 prune_bound(u64 c, u64 sc, int start) {
    u64 M = X / c;
    if (sc <= M) return sc;
    double rho = 1.0;
    u64 prod = 1;
    for (int j = start; ; j++) {
        if (j >= np) { rho = 1e300; break; }
        u64 r = primes[j];
        if (prod > M / r) break;
        prod *= r;
        rho *= (double)r / (double)(r - 1);
    }
    double b = (double)M * rho * (1.0 + 1e-9) + 2.0;
    return b > 1.8e19 ? ~0ULL : (u64)b;
}

static void dfs(u64 a, u64 last, u64 s, int start) {
    nodes++;
    u64 hi = X / a;
    if (s <= hi + 1) {
        if (hi <= root_g) {
            unsigned *lo = bprm + boff[s], *up = bprm + boff[s + 1];
            while (lo < up) {
                unsigned *mid = lo + (up - lo) / 2;
                if (*mid > last) up = mid; else lo = mid + 1;
            }
            for (; lo < bprm + boff[s + 1] && *lo <= hi; lo++) {
                titer++;
                count++;
            }
        } else {
            u64 tmin = isqrt64((last + 1) / s);
            if (tmin < 1) tmin = 1;
            while (s * tmin * tmin - 1 <= last) tmin++;
            u64 tmax = isqrt64((hi + 1) / s);
            for (u64 t = tmin; t <= tmax; t++) {
                u64 p = s * t * t - 1;
                titer++;
                if (p <= root_g ? !sv[p] : is_prime(p)) count++;
            }
        }
    }
    for (int i = start; i < np; i++) {
        u64 q = primes[i];
        if (q > hi / q) break;
        u64 c = a * q;
        for (int e = 1;; e++) {
            u64 sg = local_part(i, q, e);
            u64 g = gcd64(s, sg);
            u64 sc = s / g * (sg / g);
            if (e >= 2 && sc == 1) count++;
            if (c <= X / (q + 1) && sc <= prune_bound(c, sc, i + 1)) dfs(c, q, sc, i + 1);
            if (c > X / q) break;
            c *= q;
        }
    }
}

int main(int argc, char **argv) {
    X = (u64)strtold(argv[1], 0);
    u64 root = isqrt64(X) + 3;
    sv = calloc(root + 2, 1);
    root_g = root;
    primes = malloc(sizeof(int) * (root / 2 + 10));
    for (u64 i = 2; i <= root; i++) {
        if (!sv[i]) {
            primes[np++] = i;
            for (u64 j = i * i; j <= root; j += i) sv[j] = 1;
        }
    }
    sf = malloc(sizeof(u64) * (root + 3));
    for (u64 i = 0; i <= root + 2; i++) sf[i] = i ? i : 1;
    for (int k = 0; k < np; k++) {
        u64 p = primes[k];
        for (u64 m = p * p; m <= root + 2; m *= p * p)
            for (u64 j = m; j <= root + 2; j += m) sf[j] /= p * p;
    }
    u64 cr = (u64)cbrt(2.0 * (double)X) + 4;
    trial = malloc(sizeof(int) * (cr + 10));
    for (int k = 0; k < np && primes[k] <= cr; k++) trial[nt++] = primes[k];
    boff = calloc(root + 3, sizeof(unsigned));
    for (int k = 0; k < np; k++) {
        u64 p = primes[k];
        if (p + 1 <= root + 2) boff[sf[p + 1] + 1]++;
    }
    for (u64 k = 1; k <= root + 2; k++) boff[k] += boff[k - 1];
    bprm = malloc(sizeof(unsigned) * (boff[root + 2] + 1));
    {
        unsigned *fill = calloc(root + 3, sizeof(unsigned));
        for (int k = 0; k < np; k++) {
            u64 p = primes[k];
            if (p + 1 <= root + 2) {
                u64 key = sf[p + 1];
                bprm[boff[key] + fill[key]++] = p;
            }
        }
        free(fill);
    }
    sg2 = malloc(sizeof(u64) * np);
    for (int i = 0; i < np; i++) sg2[i] = power_sigma_part(primes[i], 2);
    ncube = 0;
    while (ncube < np && (u64)primes[ncube] * primes[ncube] * primes[ncube] <= X) ncube++;
    sg_hi = calloc((u64)(ncube + 1) * maxe, sizeof(u64));
    for (int i = 0; i < ncube; i++) {
        u64 pw = (u64)primes[i] * primes[i] * primes[i];
        for (int e = 3; e < maxe && pw <= X; e++, pw *= primes[i])
            sg_hi[(u64)i * maxe + e] = power_sigma_part(primes[i], e);
    }
    count = 1;
    dfs(1, 1, 1, 0);
    printf("%llu %llu %llu %llu %llu\n", X, count, nodes, titer, ptests);
    return 0;
}
