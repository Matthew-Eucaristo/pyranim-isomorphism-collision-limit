#!/usr/bin/env python3
"""Independent verification for Open Question 4 of arXiv:2611.16153."""

from collections import Counter
from fractions import Fraction
import math


def catalan(n: int) -> int:
    return math.comb(2 * n, n) // (n + 1)


def sym_primitive(k: int) -> int:
    m = k - 1
    return math.comb(m, m // 2)


def gen_dyck_paths(N: int) -> list[str]:
    res: list[str] = []

    def dfs(u: int, d: int, cur: list[str]) -> None:
        if u == N and d == N:
            res.append("".join(cur))
            return
        if u < N:
            cur.append("U")
            dfs(u + 1, d, cur)
            cur.pop()
        if d < u:
            cur.append("D")
            dfs(u, d + 1, cur)
            cur.pop()

    dfs(0, 0, [])
    return res


def reverse_dyck(p: str) -> str:
    return "".join("D" if ch == "U" else "U" for ch in reversed(p))


def canonical_uuig_key(path: str) -> tuple[str, ...]:
    comps: list[str] = []
    h = 0
    start = 0
    for i, ch in enumerate(path):
        h += 1 if ch == "U" else -1
        if h == 0:
            sub = path[start : i + 1]
            comps.append(min(sub, reverse_dyck(sub)))
            start = i + 1
    comps.sort()
    return tuple(comps)


def exact_S2_generating_function(max_N: int) -> list[int]:
    """Compute exact sum_{|G|=N} |cl(G)|^2 for N = 0..max_N via Bessel GF."""
    F = [[Fraction(0)] * (max_N + 1) for _ in range(max_N + 1)]
    F[0][0] = Fraction(1)

    def mul_B(F_mat, k: int, scale: int, power: int):
        max_m = max_N // k
        base = [Fraction(scale**m, math.factorial(m) ** 2) for m in range(max_m + 1)]
        res = [Fraction(0)] * (max_m + 1)
        res[0] = Fraction(1)
        e = power
        while e > 0:
            if e & 1:
                nres = [Fraction(0)] * (max_m + 1)
                for i in range(max_m + 1):
                    if res[i]:
                        for j in range(max_m + 1 - i):
                            nres[i + j] += res[i] * base[j]
                res = nres
            e >>= 1
            if e:
                nbase = [Fraction(0)] * (max_m + 1)
                for i in range(max_m + 1):
                    if base[i]:
                        for j in range(max_m + 1 - i):
                            nbase[i + j] += base[i] * base[j]
                base = nbase
        NF = [[Fraction(0)] * (max_N + 1) for _ in range(max_N + 1)]
        for dz in range(max_N + 1):
            for dt in range(dz + 1):
                val = F_mat[dz][dt]
                if not val:
                    continue
                for m in range(max_m + 1):
                    if dz + k * m > max_N or dt + m > max_N:
                        break
                    NF[dz + k * m][dt + m] += val * res[m]
        return NF

    for k in range(1, max_N + 1):
        s = sym_primitive(k)
        p = (catalan(k - 1) - s) // 2
        if s:
            F = mul_B(F, k, 1, s)
        if p:
            F = mul_B(F, k, 4, p)

    out = [0] * (max_N + 1)
    for N in range(1, max_N + 1):
        val = sum(F[N][r] * (math.factorial(r) ** 2) for r in range(1, N + 1))
        assert val.denominator == 1
        out[N] = val.numerator
    return out


def verify_direct_enumeration(max_N: int = 7) -> None:
    gf_S2 = exact_S2_generating_function(max_N)
    for N in range(1, max_N + 1):
        paths = gen_dyck_paths(N)
        assert len(paths) == catalan(N)
        classes = Counter(canonical_uuig_key(p) for p in paths)
        S2_direct = sum(sz * sz for sz in classes.values())
        assert S2_direct == gf_S2[N], f"Mismatch at N={N}: {S2_direct} vs {gf_S2[N]}"
        # Check Lemma 1 on every single isomorphism class
        for key, sz in classes.items():
            r = len(key)
            assert sz <= (2**r) * math.factorial(r)
            assert sz * (2**r) <= 4**N
    print(f"[OK] Verified exact class counts, Bessel GF S2(N), and Lemma 1 on all Dyck paths for N=1..{max_N}.")


def verify_asymptotic_witness() -> None:
    # Verify that at large N, the explicit witness G_N achieves (|cl(G_N)| / C_N)^{2/n} -> 1
    prev = 0.0
    for log10_N in [6, 12, 30, 100, 300]:
        ln_N = log10_N * math.log(10)
        log4N = ln_N / math.log(4)
        k = math.ceil(log4N + 1.5 * math.log(log4N) / math.log(4) + 3)
        # Check p_k >= r = floor(N / k) via exact lgamma on k (k <= 510!)
        ln_Ckm1 = math.lgamma(2 * k - 1) - math.lgamma(k) - math.lgamma(k + 1)
        ln_sk = math.lgamma(k) - math.lgamma((k - 1) // 2 + 1) - math.lgamma(k - (k - 1) // 2)
        ln_r = ln_N - math.log(k)
        assert ln_Ckm1 - math.log(2) > ln_r + 0.1 and ln_Ckm1 > ln_sk + 2
        # Lower bound on (2/N) * (ln(r! 2^r) - N ln 4) using r! >= (r/e)^r
        # r/N >= 1/k - 1/N
        ratio_r_N = 1.0 / k - 10.0 ** (-log10_N)
        ln_2r_over_e = ln_r + math.log(2) - 1.0
        exponent = 2.0 * (ratio_r_N * ln_2r_over_e - math.log(4))
        root_lb = math.exp(exponent)
        assert root_lb > prev, f"Expected increasing lower bound: {root_lb} <= {prev}"
        prev = root_lb
    assert prev > 0.85
    print(f"[OK] Verified explicit witness lower bound (|cl(G_N)|/C_N)^(2/n) rises monotonically to {prev:.4f} at N=10^300 (and -> 1 as N->inf).")


def main() -> None:
    verify_direct_enumeration(7)
    verify_asymptotic_witness()


if __name__ == "__main__":
    main()
