"""Recompute the numerical statements made about the bounds B(n,k) of the remark "Finite n" and D(n,k) of
Corollary 7.2.

B(n,k) is Clique(n,k).bound() from clique_vertex_bound.py. D(n,k) = 4.6355 + Psi(4 ln2 N max(1,eta)/lambda - 2),
Psi(r) = log2(e(r + 2 sqrt r + 2)), is the first bound of Corollary 7.2.

Without arguments every part runs. A part can be run alone:
    check_numbers.py 1          the largest B(n,k) for 12 <= j <= 37, n = 2^j
    check_numbers.py 2          the rows of the table at p = 1/2
    check_numbers.py 3 16 20    the range 2^-3600 <= lambda <= 1 at n = 2^16 and 2^20
    check_numbers.py 4 12 16    below the clique number at n = 2^12 and 2^16
    check_numbers.py 5 3 4 5    exact spectra at n = 3, 4, 5
"""
import functools
import sys

import mpmath as mp

from clique_vertex_bound import Clique

print = functools.partial(print, flush=True)
mp.mp.dps = 60


def log2(x):
    return mp.log(x) / mp.log(2)


def psi(r):
    r = max(mp.mpf(0), r)
    return log2(mp.e * (r + 2 * mp.sqrt(r) + 2))


def lam_eta(n, k):
    m = k * (k - 1) // 2
    lam = mp.binomial(n, k) * mp.mpf(2) ** (-m)
    eta = mp.mpf(0)
    for j in range(2, k):
        eta += mp.binomial(k, j) * mp.binomial(n - k, k - j) * mp.mpf(2) ** (-(m - j * (j - 1) // 2))
    return lam, eta


def d_bound(n, k):
    lam, eta = lam_eta(n, k)
    return mp.mpf("4.6355") + psi(4 * mp.log(2) * mp.binomial(n, 2) * max(mp.mpf(1), eta) / lam - 2)


def lam_of(n, k):
    return mp.binomial(n, k) * mp.mpf(2) ** (-(k * (k - 1) // 2))


def f(x, d=4):
    return mp.nstr(x, d)


def part1():
    print("(1) n = 2^j, 12 <= j <= 37, every k with 2^-12 <= lambda <= 64")
    small, large = [], []
    for j in range(12, 38):
        n = 2 ** j
        for k in range(3, 200):
            lam = lam_of(n, k)
            if lam < mp.mpf(2) ** -12:
                break
            if lam <= 64:
                r = Clique(n, k).bound()
                (small if lam <= 11 else large).append((r["B"] if r else mp.inf, j, k, lam))
    top = max(small)
    print("    lambda <= 11: %d pairs, largest B = %s at n=2^%d, k=%d" % (len(small), f(top[0]), top[1], top[2]))
    print("    11 < lambda <= 64: %d pairs" % len(large))
    for B, j, k, lam in large:
        print("        n=2^%d k=%d lambda=%s B=%s" % (j, k, f(lam, 3), f(B, 3)))


def part2():
    print("(2) rows of the table at p = 1/2")
    for j, k in [(12, 19), (17, 28), (24, 41), (33, 58), (32, 56), (36, 64)]:
        r = Clique(2 ** j, k).bound()
        lam = lam_of(2 ** j, k)
        print("    n=2^%d k=%d lambda=%s B=%s limit=%s V/I=%s"
              % (j, k, f(lam), f(r["B"], 3), f(2 + log2(mp.e * (5 + 4 * lam)), 3), f(r["V_over_I"], 3)))


def part3(j):
    n = 2 ** j
    worst_sum, worst_gap, count, last = mp.mpf(0), -mp.inf, 0, None
    for k in range(3, 400):
        lam = lam_of(n, k)
        if lam > 1:
            continue
        if lam < mp.mpf(2) ** -3600:
            break
        r = Clique(n, k).bound()
        s = r["Ap"] + r["V_over_I"]
        worst_sum = max(worst_sum, s)
        worst_gap = max(worst_gap, r["B"] - (2 + log2(mp.e * (5 + 4 * lam))))
        count, last = count + 1, s
    print("(3) n=2^%d: %d values of k with 2^-3600 <= lambda <= 1, max A/I+V/I = %s (at the last k %s), "
          "max B - limit = %s" % (j, count, f(worst_sum), f(last), f(worst_gap)))


def part4(j):
    n = 2 ** j
    k1 = next(k for k in range(3, 400) if lam_of(n, k) <= 11)
    values, dev_high, dev_low = [], mp.mpf(0), mp.mpf(0)
    for k in range(3, k1 + 1):
        D = d_bound(n, k)
        r = Clique(n, k).bound()
        B = r["B"] if r else mp.inf
        width = k * (k - 1) // 2 + mp.mpf("7.33")
        values.append((min(D, B, width), k))
        ref = mp.mpf("4.6355") + log2(8 * mp.e * mp.log(2)) + 2 * log2(k * (k - 1) // 2)
        if 6 <= k <= k1 - 3:
            dev_high = max(dev_high, abs(D - ref))
        if 3 <= k <= 5:
            dev_low = max(dev_low, abs(D - ref))
    top = max(values)
    print("(4) n=2^%d: k1=%d, largest of min(D, B, C(k,2)+7.33) = %s at k=%d, |D - reference| <= %s for "
          "6<=k<=k1-3 and <= %s for 3<=k<=5" % (j, k1, f(top[0], 3), top[1], f(dev_high, 2), f(dev_low, 2)))


def part5(n):
    from clique_n7_check import main as exact_case
    exact_case(n)


if __name__ == "__main__":
    parts = {"1": part1, "2": part2, "3": part3, "4": part4, "5": part5}
    defaults = {"3": (16, 20, 30, 40), "4": (12, 16, 20, 24, 32, 40), "5": (3, 4, 5, 6)}
    for tag in ([sys.argv[1]] if len(sys.argv) > 1 else sorted(parts)):
        if tag in defaults:
            for x in [int(a) for a in sys.argv[2:]] or defaults[tag]:
                parts[tag](x)
        else:
            parts[tag]()
