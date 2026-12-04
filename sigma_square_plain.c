#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned long long u64;
typedef __uint128_t u128;

static u64 X, count, nodes, titer, ptests;
static int *primes, np, *trial, nt;
static u64 *sf;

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

static int is_prime(u64 n) {
    static const u64 sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return 0;
    for (int i = 0; i < 12; i++)
        if (n % sp[i] == 0) return n == sp[i];
    u64 d = n - 1;
    int r = 0;
    while (!(d & 1)) { d >>= 1; r++; }
    for (int i = 0; i < 12; i++) {
        u64 x = powmod(sp[i], d, n);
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

static void dfs(u64 a, u64 last, u64 s, int start) {
    nodes++;
    u64 hi = X / a;
    if (s <= hi + 1) {
        u64 tmin = isqrt64((last + 1) / s);
        if (tmin < 1) tmin = 1;
        while (s * tmin * tmin - 1 <= last) tmin++;
        u64 tmax = isqrt64((hi + 1) / s);
        for (u64 t = tmin; t <= tmax; t++) {
            u64 p = s * t * t - 1;
            titer++;
            if (p > last) {
                ptests++;
                if (is_prime(p)) count++;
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
            if (c <= X / (q + 1)) dfs(c, q, sc, i + 1);
            if (c > X / q) break;
            c *= q;
        }
    }
}

int main(int argc, char **argv) {
    X = (u64)strtold(argv[1], 0);
    u64 root = isqrt64(X) + 3;
    char *sv = calloc(root + 2, 1);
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
