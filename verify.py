#!/usr/bin/env python3
"""Executable exact-arithmetic verification suite for:

  "Integral-Axis Saturation and Unbounded Same-Pool Non-Matroidality of
   Multi-Weight Cyclotomic Gauss-Sum p-Adic Valuation Lattices"
  Daniel Fredriksen (Quantyra Inc., December 17, 2026)

Pure Python 3 standard library, 100% zero-float exact integer, polynomial,
Hensel-lifting, Smith-Normal-Form, and fraction-free Bareiss arithmetic.
Zero assert statements; failed Boolean checks raise RuntimeError (and
non-Boolean predicate inputs raise TypeError).

Scope note: This script verifies pure algebraic number theory and p-adic
lattice results. Ordinary BPP versus BQP remains strictly open.
"""

from itertools import combinations
from math import gcd
import time


def check(cond, msg):
    if type(cond) is not bool:
        raise TypeError(f"check condition must be bool, got {type(cond).__name__}: {msg}")
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


# =============================================================================
# 1. Exact Integer, Modular, Polynomial, and Matrix Primitives
# =============================================================================

def is_prime_small(n):
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def euler_phi_int(n):
    check(n >= 1, "euler_phi_int requires n >= 1")
    res = n
    tmp = n
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            while tmp % d == 0:
                tmp //= d
            res = (res // d) * (d - 1)
        d += 1 if d == 2 else 2
    if tmp > 1:
        res = (res // tmp) * (tmp - 1)
    return res


def vp_int(n, p):
    check(n != 0 and p >= 2, "vp_int requires nonzero n and prime p >= 2")
    x = abs(n)
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v, x


def v2_int(n):
    check(n != 0, "v2_int requires nonzero integer")
    x = abs(n)
    return (x & -x).bit_length() - 1


def bareiss_det_int(mat):
    """Exact fraction-free Bareiss integer determinant."""
    n = len(mat)
    check(n >= 1 and all(len(r) == n for r in mat), "bareiss_det_int requires nonempty square matrix")
    a = [list(row) for row in mat]
    sign = 1
    prev_piv = 1
    for k in range(n - 1):
        piv = a[k][k]
        if piv == 0:
            swap_r = -1
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    swap_r = r
                    break
            if swap_r == -1:
                return 0
            a[k], a[swap_r] = a[swap_r], a[k]
            sign = -sign
            piv = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            for j in range(k + 1, n):
                num = a[i][j] * piv - aik * a[k][j]
                if k > 0:
                    check(num % prev_piv == 0, "non-exact division in Bareiss determinant")
                    a[i][j] = num // prev_piv
                else:
                    a[i][j] = num
            a[i][k] = 0
        prev_piv = piv
    return sign * a[n - 1][n - 1]


def det_mod_pk(mat, p, k):
    """Exact determinant modulo p^k using valuation-minimal pivoting over Z/p^k Z."""
    n = len(mat)
    check(n >= 1 and all(len(r) == n for r in mat), "det_mod_pk requires square matrix")
    mod = p ** k
    a = [[x % mod for x in row] for row in mat]
    sign = 1
    det_acc = 1
    total_v = 0
    for col in range(n):
        best_r = -1
        best_v = k
        for r in range(col, n):
            val = a[r][col]
            if val != 0:
                vr, _ = vp_int(val, p)
                if vr < best_v:
                    best_v = vr
                    best_r = r
                    if best_v == 0:
                        break
        if best_r == -1:
            return 0
        if best_r != col:
            a[col], a[best_r] = a[best_r], a[col]
            sign = -sign
        total_v += best_v
        if total_v >= k:
            return 0
        piv = a[col][col]
        pk_piv = 1 if best_v == 0 else (p ** best_v)
        check(piv % pk_piv == 0, "det_mod_pk pivot divisible by p^best_v")
        piv_unit = piv // pk_piv
        det_acc = (det_acc * piv_unit) % mod
        inv_unit = pow(piv_unit, -1, mod)
        for r in range(col + 1, n):
            val_r = a[r][col]
            if val_r != 0:
                check(val_r % pk_piv == 0, "det_mod_pk entry divisible by p^best_v")
                fac = ((val_r // pk_piv) * inv_unit) % mod
                a[r][col] = 0
                for j in range(col + 1, n):
                    a[r][j] = (a[r][j] - fac * a[col][j]) % mod
    res = (det_acc * (p ** total_v)) % mod
    return (-res) % mod if sign < 0 else res


def det_small_direct_mod(mat, mod):
    """Direct closed-form determinant for 2x2 or 3x3 matrices modulo mod."""
    n = len(mat)
    if n == 2:
        return (mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]) % mod
    if n == 3:
        a, b, c = mat[0]
        d, e, f = mat[1]
        g, h, i = mat[2]
        return (a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)) % mod
    raise ValueError(f"det_small_direct_mod expects 2x2 or 3x3, got {n}")


def fp_matrix_rank(mat, p):
    if not mat:
        return 0
    nr = len(mat)
    nc = len(mat[0])
    a = [[x % p for x in row] for row in mat]
    r = 0
    for c in range(nc):
        piv = -1
        for i in range(r, nr):
            if a[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv_p = pow(a[r][c], -1, p)
        for j in range(c, nc):
            a[r][j] = (a[r][j] * inv_p) % p
        for i in range(nr):
            if i != r and a[i][c] != 0:
                fac = a[i][c]
                for j in range(c, nc):
                    a[i][j] = (a[i][j] - fac * a[r][j]) % p
        r += 1
        if r == nr:
            break
    return r


def gf2_rank(rows):
    basis = {}
    for row in rows:
        x = row
        while x:
            hb = x.bit_length() - 1
            if hb in basis:
                x ^= basis[hb]
            else:
                basis[hb] = x
                break
    return len(basis)


def solve_mod_pk_unit_det(mat, rhs, p, k):
    """Solve M * x === rhs (mod p^k) for square M with det(M) not divisible by p."""
    n = len(mat)
    mod = p ** k
    a = [[mat[i][j] % mod for j in range(n)] + [rhs[i] % mod] for i in range(n)]
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if a[r][col] % p != 0:
                piv = r
                break
        check(piv != -1, "matrix not invertible mod p in solve_mod_pk_unit_det")
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
        inv_p = pow(a[col][col], -1, mod)
        for j in range(col, n + 1):
            a[col][j] = (a[col][j] * inv_p) % mod
        for r in range(n):
            if r != col and a[r][col] != 0:
                fac = a[r][col]
                for j in range(col, n + 1):
                    a[r][j] = (a[r][j] - fac * a[col][j]) % mod
    return tuple(a[i][n] % mod for i in range(n))


def snf_lattice_index_mod(mat, nc, p, m_v, mod):
    """Exact index [Z^nc : L] for L = {x : mat * x === 0 (mod p^{m_v})} via unimodular SNF."""
    nr = len(mat)
    if nr == 0:
        return 1
    work = [[x % mod for x in row] for row in mat]
    piv_idx = 0
    piv_exps = []
    for _ in range(min(nr, nc)):
        best_v = m_v
        bi, bj = -1, -1
        for i in range(piv_idx, nr):
            row_i = work[i]
            for j in range(piv_idx, nc):
                val = row_i[j]
                if val != 0:
                    if val % p != 0:
                        best_v = 0
                        bi, bj = i, j
                        break
                    v_ij, _ = vp_int(val, p)
                    if v_ij < best_v:
                        best_v = v_ij
                        bi, bj = i, j
            if best_v == 0:
                break
        if bi == -1:
            break
        if bi != piv_idx:
            work[piv_idx], work[bi] = work[bi], work[piv_idx]
        if bj != piv_idx:
            for i in range(piv_idx, nr):
                work[i][piv_idx], work[i][bj] = work[i][bj], work[i][piv_idx]
        piv_exps.append(best_v)
        pk = 1 if best_v == 0 else (p ** best_v)
        check(work[piv_idx][piv_idx] % pk == 0, "snf pivot divisible by p^best_v")
        u = work[piv_idx][piv_idx] // pk
        inv_u = pow(u, -1, mod)
        row_p = work[piv_idx]
        row_p[piv_idx] = pk
        for j in range(piv_idx + 1, nc):
            row_p[j] = (row_p[j] * inv_u) % mod
        for i in range(piv_idx + 1, nr):
            val_i = work[i][piv_idx]
            if val_i != 0:
                check(best_v == 0 or (val_i % pk == 0), "snf elimination entry divisible by p^best_v")
                fac = val_i if best_v == 0 else (val_i // pk)
                work[i][piv_idx] = 0
                for j in range(piv_idx + 1, nc):
                    work[i][j] = (work[i][j] - fac * row_p[j]) % mod
        piv_idx += 1
    return p ** sum(m_v - e for e in piv_exps)


# =============================================================================
# 2. Polynomial Arithmetic, Rabin Irreducibility, Cyclotomics, & Hensel Lifting
# =============================================================================

def poly_trim(a):
    out = list(a)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out) if out else (0,)


def poly_mod_m(a, m):
    out = [c % m for c in a]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out) if out else (0,)


def poly_add_mod_m(a, b, m):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % m for i in range(n)]
    return poly_mod_m(res, m)


def poly_sub_mod_m(a, b, m):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % m for i in range(n)]
    return poly_mod_m(res, m)


def poly_mul_int(a, b):
    """Exact unreduced integer polynomial product in Z[X]."""
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] += ai * bj
    return poly_trim(res)


def poly_mul_mod_m(a, b, m):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] = (res[i + j] + ai * bj) % m
    return poly_mod_m(res, m)


def poly_divmod_monic_mod_m(a, b, m):
    """Exact polynomial division of a by monic b modulo m."""
    rem = [c % m for c in a]
    d = len(b) - 1
    check(d >= 0 and b[-1] % m == 1, "divisor must be monic mod m")
    if len(rem) <= d:
        return (0,), poly_mod_m(rem, m)
    q = [0] * (len(rem) - d)
    for deg in range(len(rem) - 1, d - 1, -1):
        c = rem[deg] % m
        if c:
            q[deg - d] = c
            for j in range(d + 1):
                rem[deg - d + j] = (rem[deg - d + j] - c * b[j]) % m
    return poly_mod_m(q, m), poly_mod_m(rem[:d], m)


def poly_divmod_fp(a, b, p):
    a_t = poly_mod_m(a, p)
    b_t = poly_mod_m(b, p)
    check(b_t != (0,), "division by zero polynomial over F_p")
    da = len(a_t) - 1
    db = len(b_t) - 1
    if da < db or a_t == (0,):
        return (0,), a_t
    rem = list(a_t)
    q = [0] * (da - db + 1)
    inv_lb = pow(b_t[-1], -1, p)
    for deg in range(da, db - 1, -1):
        c = (rem[deg] * inv_lb) % p
        if c:
            q[deg - db] = c
            for j in range(db + 1):
                rem[deg - db + j] = (rem[deg - db + j] - c * b_t[j]) % p
    return poly_mod_m(q, p), poly_mod_m(rem[:db], p)


def poly_xgcd_fp(a, b, p):
    r0, r1 = poly_mod_m(a, p), poly_mod_m(b, p)
    s0, s1 = (1,), (0,)
    t0, t1 = (0,), (1,)
    while r1 != (0,):
        q, r2 = poly_divmod_fp(r0, r1, p)
        s2 = poly_sub_mod_m(s0, poly_mul_mod_m(q, s1, p), p)
        t2 = poly_sub_mod_m(t0, poly_mul_mod_m(q, t1, p), p)
        r0, r1, s0, s1, t0, t1 = r1, r2, s1, s2, t1, t2
    if r0 == (0,):
        return (0,), (0,), (0,)
    inv_l = pow(r0[-1], -1, p)
    return (
        tuple((c * inv_l) % p for c in r0),
        tuple((c * inv_l) % p for c in s0),
        tuple((c * inv_l) % p for c in t0),
    )


def poly_pow_mod_fp(base, exp, mod_poly, p):
    res = (1,)
    cur = poly_divmod_fp(base, mod_poly, p)[1]
    e = exp
    while e > 0:
        if e & 1:
            res = poly_divmod_fp(poly_mul_mod_m(res, cur, p), mod_poly, p)[1]
        cur = poly_divmod_fp(poly_mul_mod_m(cur, cur, p), mod_poly, p)[1]
        e >>= 1
    return res


def fp_poly_is_irreducible(poly, p):
    """Exact Rabin irreducibility test over F_p[X]."""
    if not is_prime_small(p):
        return False
    f = poly_mod_m(poly, p)
    n = len(f) - 1
    if n < 1 or f[-1] == 0:
        return False
    if n == 1:
        return True
    inv_l = pow(f[-1], -1, p)
    f = tuple((c * inv_l) % p for c in f)
    # Prime divisors of n
    primes_n = []
    tmp = n
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            primes_n.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1 if d == 2 else 2
    if tmp > 1:
        primes_n.append(tmp)
    # Check x^{p^n} === x (mod f)
    xp = (0, 1)
    x_pn = xp
    for _ in range(n):
        x_pn = poly_pow_mod_fp(x_pn, p, f, p)
    if x_pn != xp:
        return False
    # Check gcd(x^{p^{n/q}} - x, f) == 1 for each prime q | n
    for q in primes_n:
        x_pq = xp
        for _ in range(n // q):
            x_pq = poly_pow_mod_fp(x_pq, p, f, p)
        g, _, _ = poly_xgcd_fp(poly_sub_mod_m(x_pq, xp, p), f, p)
        if g != (1,):
            return False
    return True


_CYCLOTOMIC_CACHE = {}


def cyclotomic_poly_int(n):
    if n in _CYCLOTOMIC_CACHE:
        return _CYCLOTOMIC_CACHE[n]
    check(n >= 1, "cyclotomic_poly_int requires n >= 1")

    def poly_div_exact_int(num, den):
        rem = list(num)
        dd = len(den) - 1
        check(den[-1] == 1, "non-monic divisor in cyclotomic division")
        q = [0] * (len(rem) - dd)
        for deg in range(len(rem) - 1, dd - 1, -1):
            c = rem[deg]
            if c:
                q[deg - dd] = c
                for j in range(dd + 1):
                    rem[deg - dd + j] -= c * den[j]
        check(all(r == 0 for r in rem), "inexact cyclotomic polynomial division")
        return tuple(q)

    cache = {}
    for d in range(1, n + 1):
        if n % d != 0:
            continue
        poly = [-1] + [0] * (d - 1) + [1]
        for k in range(1, d):
            if d % k == 0:
                poly = list(poly_div_exact_int(poly, cache[k]))
        cache[d] = tuple(poly)
    _CYCLOTOMIC_CACHE[n] = cache[n]
    return cache[n]


_HENSEL_CACHE = {}


def hensel_lift_factor(phi_poly, h_mod_p, p, target_prec):
    """Quadratic Hensel lift of Phi === h * j (mod p) to mod p^{target_prec}."""
    phi_t = poly_trim(phi_poly)
    h_t = poly_mod_m(h_mod_p, p)
    key = (phi_t, h_t, p, target_prec)
    if key in _HENSEL_CACHE:
        return _HENSEL_CACHE[key]
    check(is_prime_small(p) and target_prec >= 1, "invalid Hensel parameters")
    check(phi_t[-1] == 1 and h_t[-1] == 1, "Phi and h must be monic")
    j_t, rem0 = poly_divmod_monic_mod_m(phi_t, h_t, p)
    check(rem0 == (0,), "h_mod_p does not divide Phi mod p")
    g_p, s_t, t_t = poly_xgcd_fp(h_t, j_t, p)
    check(g_p == (1,), "factor not coprime to cofactor mod p")
    prec = 1
    mod = p
    H, J, S, T = h_t, j_t, s_t, t_t
    while prec < target_prec:
        nxt_prec = min(2 * prec, target_prec)
        nxt_mod = p ** nxt_prec
        e = poly_sub_mod_m(phi_t, poly_mul_mod_m(H, J, nxt_mod), nxt_mod)
        q_e, r_e = poly_divmod_monic_mod_m(poly_mul_mod_m(S, e, nxt_mod), J, nxt_mod)
        dH = poly_add_mod_m(poly_mul_mod_m(T, e, nxt_mod), poly_mul_mod_m(q_e, H, nxt_mod), nxt_mod)
        _, dH_red = poly_divmod_monic_mod_m(dH, H, nxt_mod)
        H_new = poly_add_mod_m(H, dH_red, nxt_mod)
        J_new = poly_add_mod_m(J, r_e, nxt_mod)
        f_err = poly_sub_mod_m(
            poly_add_mod_m(poly_mul_mod_m(S, H_new, nxt_mod), poly_mul_mod_m(T, J_new, nxt_mod), nxt_mod),
            (1,),
            nxt_mod,
        )
        q_f, r_f = poly_divmod_monic_mod_m(poly_mul_mod_m(S, f_err, nxt_mod), J_new, nxt_mod)
        S_new = poly_sub_mod_m(S, r_f, nxt_mod)
        T_tmp = poly_add_mod_m(poly_mul_mod_m(T, f_err, nxt_mod), poly_mul_mod_m(q_f, H_new, nxt_mod), nxt_mod)
        _, T_err = poly_divmod_monic_mod_m(T_tmp, H_new, nxt_mod)
        T_new = poly_sub_mod_m(T, T_err, nxt_mod)
        H, J, S, T = H_new, J_new, S_new, T_new
        prec = nxt_prec
        mod = nxt_mod
    check(poly_sub_mod_m(phi_t, poly_mul_mod_m(H, J, mod), mod) == (0,), "Hensel lift check failed")
    res = (H, J)
    _HENSEL_CACHE[key] = res
    return res


def poly_inv_mod_H_pN(poly_a, H_N, h_mod_p, p, prec):
    mod = p ** prec
    g_p, s_p, _ = poly_xgcd_fp(poly_mod_m(poly_a, p), h_mod_p, p)
    check(g_p == (1,), "element is not a unit mod (p, h)")
    inv = s_p
    cur_p = 1
    while cur_p < prec:
        nxt_p = min(2 * cur_p, prec)
        nxt_m = p ** nxt_p
        _, ai = poly_divmod_monic_mod_m(poly_mul_mod_m(poly_a, inv, nxt_m), H_N, nxt_m)
        _, inv = poly_divmod_monic_mod_m(poly_mul_mod_m(inv, poly_sub_mod_m((2,), ai, nxt_m), nxt_m), H_N, nxt_m)
        cur_p = nxt_p
    _, chk = poly_divmod_monic_mod_m(poly_mul_mod_m(poly_a, inv, mod), H_N, mod)
    check(chk == (1,), "Newton inverse failed")
    return inv


def stickelberger_base_p_data(A_w, p, f):
    digits = []
    cur = A_w
    s_p = 0
    D_prod = 1
    for _ in range(f):
        d_i = cur % p
        cur //= p
        digits.append(d_i)
        s_p += d_i
        fac = 1
        for k in range(2, d_i + 1):
            fac *= k
        D_prod *= fac
    return tuple(digits), s_p, D_prod % p


# =============================================================================
# 3. Finite Fields F_{p^f} and Cyclotomic Ring O_L = Z[zeta_ell, zeta_p]
# =============================================================================

class FiniteFieldFpf:
    def __init__(self, p, mod_poly, gen=None):
        check(is_prime_small(p), "p must be prime")
        mp = poly_mod_m(mod_poly, p)
        check(len(mp) >= 2 and mp[-1] == 1 and fp_poly_is_irreducible(mp, p), "mod_poly must be monic irreducible")
        self.p = p
        self.f = len(mp) - 1
        self.q = p ** self.f
        self.mod_poly = mp
        self.zero = (0,) * self.f
        self.one = (1,) + (0,) * (self.f - 1)
        if gen is None:
            gen = (0, 1) + (0,) * (self.f - 2) if self.f >= 2 else (1,)
        self.gen = tuple(c % p for c in gen)
        check(len(self.gen) == self.f, "generator length mismatch")
        # Build power table and verify primitivity
        pows = [self.one]
        seen = {self.one}
        for _ in range(self.q - 2):
            nxt = self.mul(pows[-1], self.gen)
            check(nxt not in seen, "generator is not primitive in F_{p^f}^*")
            seen.add(nxt)
            pows.append(nxt)
        check(self.mul(pows[-1], self.gen) == self.one, "generator order != q - 1")
        self.pows = tuple(pows)
        # Precompute F_{p^f} -> F_p trace on power basis
        tr_basis = []
        for i in range(self.f):
            e_i = tuple(1 if j == i else 0 for j in range(self.f))
            acc = self.zero
            cur = e_i
            for _ in range(self.f):
                acc = self.add(acc, cur)
                cur = self.pow_elem(cur, p)
            check(all(acc[j] == 0 for j in range(1, self.f)), "trace did not land in F_p")
            tr_basis.append(acc[0])
        self.trace_basis = tuple(tr_basis)

    def add(self, a, b):
        return tuple((a[i] + b[i]) % self.p for i in range(self.f))

    def sub(self, a, b):
        return tuple((a[i] - b[i]) % self.p for i in range(self.f))

    def mul(self, a, b):
        prod = [0] * (2 * self.f - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        prod[i + j] = (prod[i + j] + ai * bj) % self.p
        _, rem = poly_divmod_monic_mod_m(prod, self.mod_poly, self.p)
        return rem + (0,) * (self.f - len(rem))

    def pow_elem(self, a, e):
        res = self.one
        cur = a
        n = e
        while n > 0:
            if n & 1:
                res = self.mul(res, cur)
            cur = self.mul(cur, cur)
            n >>= 1
        return res

    def pow_gen(self, k):
        return self.pows[k % (self.q - 1)]

    def trace(self, a):
        return sum(a[i] * self.trace_basis[i] for i in range(self.f)) % self.p

    def frobenius_minpoly(self, a):
        roots = []
        cur = a
        while cur not in roots:
            roots.append(cur)
            cur = self.pow_elem(cur, self.p)
        poly = [self.one]
        for r in roots:
            neg_r = self.sub(self.zero, r)
            nxt = [self.zero] * (len(poly) + 1)
            for idx, c in enumerate(poly):
                nxt[idx] = self.add(nxt[idx], self.mul(c, neg_r))
                nxt[idx + 1] = self.add(nxt[idx + 1], c)
            poly = nxt
        out = []
        for c in poly:
            check(all(c[j] == 0 for j in range(1, self.f)), "minpoly coeff not in F_p")
            out.append(c[0])
        return tuple(out)


class CyclotomicRing:
    """Exact ring O_L = Z[zeta_ell, zeta_p] with Hensel valuation engine & Bareiss norm."""

    def __init__(self, ell, p, prime_factors_mod_p):
        check(ell >= 2 and is_prime_small(p) and gcd(ell, p) == 1, "invalid (ell, p)")
        self.ell = ell
        self.p = p
        self.phi_ell = cyclotomic_poly_int(ell)
        self.phi_p = cyclotomic_poly_int(p)
        self.d_ell = len(self.phi_ell) - 1
        self.d_p = len(self.phi_p) - 1
        self.deg_total = self.d_ell * self.d_p
        self.z_ell_pows = tuple(self._reduce_int([0] * k + [1], self.phi_ell) for k in range(ell))
        self.z_p_pows = tuple(self._reduce_int([0] * k + [1], self.phi_p) for k in range(p))
        clean_pf = []
        prod = (1,)
        for u_i, h_raw in prime_factors_mod_p:
            h_t = poly_mod_m(h_raw, p)
            check(fp_poly_is_irreducible(h_t, p), f"prime factor h_{u_i} reducible mod {p}")
            prod = poly_mul_mod_m(prod, h_t, p)
            clean_pf.append((u_i, h_t))
        check(prod == poly_mod_m(self.phi_ell, p), "prime factors product != Phi_ell mod p")
        self.primes = tuple(clean_pf)
        self.prime_map = dict(clean_pf)

    @staticmethod
    def _reduce_int(coeffs, monic_mod):
        rem = list(coeffs)
        d = len(monic_mod) - 1
        if len(rem) < d:
            rem.extend([0] * (d - len(rem)))
        for deg in range(len(rem) - 1, d - 1, -1):
            c = rem[deg]
            if c:
                for j in range(d + 1):
                    rem[deg - d + j] -= c * monic_mod[j]
        return tuple(rem[:d])

    def zero_elem(self):
        return tuple((0,) * self.d_ell for _ in range(self.d_p))

    def is_zero(self, elem):
        return all(c == 0 for row in elem for c in row)

    def add(self, a, b):
        return tuple(tuple(a[j][i] + b[j][i] for i in range(self.d_ell)) for j in range(self.d_p))

    def sub(self, a, b):
        return tuple(tuple(a[j][i] - b[j][i] for i in range(self.d_ell)) for j in range(self.d_p))

    def scale_int(self, k, elem):
        return tuple(tuple(k * c for c in row) for row in elem)

    def scale_unramified(self, c_poly, elem):
        out = []
        for j in range(self.d_p):
            row = elem[j]
            prod = [0] * (len(c_poly) + self.d_ell - 1)
            for ia, va in enumerate(c_poly):
                if va:
                    for ib, vb in enumerate(row):
                        if vb:
                            prod[ia + ib] += va * vb
            out.append(self._reduce_int(prod, self.phi_ell))
        return tuple(out)

    def galois_tau(self, a, elem):
        check(gcd(a, self.ell) == 1, "gcd(a, ell) != 1")
        out = []
        for j in range(self.d_p):
            acc = [0] * self.d_ell
            row = elem[j]
            for i in range(self.d_ell):
                ci = row[i]
                if ci:
                    zi = self.z_ell_pows[(a * i) % self.ell]
                    for m_i in range(self.d_ell):
                        acc[m_i] += ci * zi[m_i]
            out.append(tuple(acc))
        return tuple(out)

    def mul(self, a, b):
        acc = [[0] * (2 * self.d_ell - 1) for _ in range(2 * self.d_p - 1)]
        for jp in range(self.d_p):
            for kp in range(self.d_p):
                dst = acc[jp + kp]
                ra, rb = a[jp], b[kp]
                for ia in range(self.d_ell):
                    va = ra[ia]
                    if va:
                        for ib in range(self.d_ell):
                            if rb[ib]:
                                dst[ia + ib] += va * rb[ib]
        for deg in range(2 * self.d_p - 2, self.d_p - 1, -1):
            row_d = acc[deg]
            if any(row_d):
                for j in range(self.d_p + 1):
                    cj = self.phi_p[j]
                    if cj:
                        tgt = acc[deg - self.d_p + j]
                        for i in range(len(row_d)):
                            tgt[i] -= cj * row_d[i]
        return tuple(self._reduce_int(acc[jp], self.phi_ell) for jp in range(self.d_p))

    def gauss_sum(self, ff, w, t_exp=0):
        check(ff.p == self.p and (ff.q - 1) % self.ell == 0, "incompatible finite field")
        acc = [[0] * self.d_ell for _ in range(self.d_p)]
        for k in range(ff.q - 1):
            ze = self.z_ell_pows[(w * k) % self.ell]
            zp = self.z_p_pows[ff.trace(ff.pow_gen(k + t_exp))]
            for jp in range(self.d_p):
                zpj = zp[jp]
                if zpj:
                    row = acc[jp]
                    for ie in range(self.d_ell):
                        if ze[ie]:
                            row[ie] += zpj * ze[ie]
        return tuple(tuple(r) for r in acc)

    def to_pi_basis(self, elem):
        out = []
        for k in range(self.d_p):
            row = [0] * self.d_ell
            for j in range(k, self.d_p):
                c_jk = 1
                for t in range(1, k + 1):
                    c_jk = c_jk * (j - t + 1) // t
                rj = elem[j]
                for i in range(self.d_ell):
                    row[i] += c_jk * rj[i]
            out.append(tuple(row))
        return tuple(out)

    def valuation_at_prime(self, elem, prime_u):
        check(prime_u in self.prime_map, f"unknown prime label {prime_u}")
        if self.is_zero(elem):
            return None
        h_mod_p = self.prime_map[prime_u]
        pi_rows = self.to_pi_basis(elem)
        prec = 4
        while True:
            mod = self.p ** prec
            H_N, _ = hensel_lift_factor(self.phi_ell, h_mod_p, self.p, prec)
            best_v = None
            all_resolved = True
            for j in range(self.d_p):
                bj = pi_rows[j]
                if all(c == 0 for c in bj):
                    continue
                _, rem = poly_divmod_monic_mod_m(bj, H_N, mod)
                if all(c == 0 for c in rem):
                    all_resolved = False
                else:
                    min_vp_j = min(vp_int(c, self.p)[0] for c in rem if c != 0)
                    cand_v = (self.p - 1) * min_vp_j + j
                    if best_v is None or cand_v < best_v:
                        best_v = cand_v
            if best_v is not None and (all_resolved or best_v < (self.p - 1) * prec):
                return best_v
            prec *= 2

    def valuation_profile(self, elem):
        return tuple(self.valuation_at_prime(elem, u_i) for u_i, _ in self.primes)

    def bareiss_norm_abs(self, elem):
        if self.is_zero(elem):
            return 0
        dim = self.deg_total
        cols = []
        for jp in range(self.d_p):
            for ie in range(self.d_ell):
                basis_e = tuple(tuple(1 if (j == jp and i == ie) else 0 for i in range(self.d_ell)) for j in range(self.d_p))
                prod = self.mul(elem, basis_e)
                cols.append([prod[j][i] for j in range(self.d_p) for i in range(self.d_ell)])
        mat = [[cols[c][r] for c in range(dim)] for r in range(dim)]
        return abs(bareiss_det_int(mat))

    def verify_stickelberger_leading_residues(self, ff, gauss_map=None):
        """Directly verify v_{P_u}(G_w(1)) = s_p and v_{P_u}(G_w(1) + D^{-1} pi^{s_p}) > s_p for all (u, w)."""
        check((ff.q - 1) % self.ell == 0, "incompatible finite field for Stickelberger check")
        k_ratio = (ff.q - 1) // self.ell
        one_el = tuple(tuple(1 if (j == 0 and i == 0) else 0 for i in range(self.d_ell)) for j in range(self.d_p))
        if self.p == 2:
            pi_el = tuple(tuple(-2 if (j == 0 and i == 0) else 0 for i in range(self.d_ell)) for j in range(self.d_p))
        else:
            pi_el = tuple(
                tuple((-1 if j == 0 else (1 if j == 1 else 0)) if i == 0 else 0 for i in range(self.d_ell))
                for j in range(self.d_p)
            )
        pi_pows = [one_el]
        checked = 0
        for w in range(1, self.ell):
            gw = gauss_map[w] if (gauss_map is not None and w in gauss_map) else self.gauss_sum(ff, w, 0)
            for u_i, _ in self.primes:
                a_uw = k_ratio * ((u_i * w) % self.ell)
                _, sp, dw = stickelberger_base_p_data(a_uw, self.p, ff.f)
                while len(pi_pows) <= sp:
                    pi_pows.append(self.mul(pi_pows[-1], pi_el))
                check(self.valuation_at_prime(gw, u_i) == sp, f"Stickelberger val F_{ff.q} (u={u_i}, w={w})")
                inv_d = pow(dw, -1, self.p)
                diff = self.add(gw, self.scale_int(inv_d, pi_pows[sp]))
                v_diff = self.valuation_at_prime(diff, u_i)
                check(v_diff is None or v_diff > sp, f"Stickelberger leading residue F_{ff.q} (u={u_i}, w={w})")
                checked += 1
        return checked


def count_lattice_realizations(ring, elems, target_profile):
    """Exact SNF inclusion-exclusion count of c in (Z/p^M Z)^d attaining target_profile."""
    p = ring.p
    e = p - 1
    g = len(ring.primes)
    d_cols = len(elems)
    check(len(target_profile) == g and d_cols >= 1, "invalid lattice realization inputs")
    m_v = max((tv + e) // e for tv in target_profile)
    mod = p ** m_v
    pi_elems = [ring.to_pi_basis(el) for el in elems]
    # Precompute local (j_pi, f_deg x d_cols) blocks mod p^m_v
    local_blocks = []
    for _, h_mp in ring.primes:
        h_lift, _ = hensel_lift_factor(ring.phi_ell, h_mp, p, m_v)
        f_deg = len(h_mp) - 1
        blocks_p = []
        for j_pi in range(e):
            blk = [[0] * d_cols for _ in range(f_deg)]
            for col in range(d_cols):
                _, rem = poly_divmod_monic_mod_m(pi_elems[col][j_pi], h_lift, mod)
                for r in range(f_deg):
                    blk[r][col] = rem[r] if r < len(rem) else 0
            blocks_p.append(blk)
        local_blocks.append(blocks_p)

    p_pow_md = p ** (m_v * d_cols)
    total = 0
    for mask in range(1 << g):
        rows = []
        bits = 0
        for i_p in range(g):
            in_s = (mask >> i_p) & 1
            bits += in_s
            req = target_profile[i_p] + in_s
            for j_pi in range(e):
                if req <= j_pi:
                    continue
                r_req = (req - j_pi + e - 1) // e
                if r_req <= 0:
                    continue
                check(m_v >= r_req, "nonnegative SNF scale exponent")
                scale = p ** (m_v - r_req)
                for row in local_blocks[i_p][j_pi]:
                    rows.append([(c * scale) % mod for c in row])
        idx_val = snf_lattice_index_mod(rows, d_cols, p, m_v, mod)
        check(p_pow_md % idx_val == 0, "index must divide p^{Md}")
        term = p_pow_md // idx_val
        total += -term if (bits & 1) else term
    return total, m_v


def compute_local_normalized_matrix_mod_p(ring, elems):
    """Return (expanded_fg_x_d_mod_p, canonical_g_x_d_mod_p_or_None) for compatible inertia elems."""
    p = ring.p
    e = p - 1
    d_cols = len(elems)
    profs = [ring.valuation_profile(el) for el in elems]
    g = len(ring.primes)
    pi_elems = [ring.to_pi_basis(el) for el in elems]
    exp_rows = []
    canon_rows = []
    is_canon = True
    for i_p, (_, h_mp) in enumerate(ring.primes):
        f_deg = len(h_mp) - 1
        vals = [profs[c][i_p] for c in range(d_cols)]
        check(all(v is not None for v in vals), "zero element in normalized matrix")
        b_i = min(vals)
        check(all((v - b_i) % e == 0 for v in vals), "incompatible inertia class")
        j_pi = b_i % e
        q_i = b_i // e
        prec = q_i + 1
        mod = p ** prec
        h_lift, _ = hensel_lift_factor(ring.phi_ell, h_mp, p, prec)
        piv_c = vals.index(b_i)
        col_res = []
        for c in range(d_cols):
            _, rem = poly_divmod_monic_mod_m(pi_elems[c][j_pi], h_lift, mod)
            rem_pad = tuple(rem[r] if r < len(rem) else 0 for r in range(f_deg))
            check(all(x % (p ** q_i) == 0 for x in rem_pad), "pivot valuation mismatch")
            col_res.append(tuple((x // (p ** q_i)) % p for x in rem_pad))
        # Divide every column by pivot column mod (h_mp, p)
        g_p, inv_piv, _ = poly_xgcd_fp(col_res[piv_c], h_mp, p)
        check(g_p == (1,), "pivot not a unit mod h_mp")
        norm_cols = []
        for c in range(d_cols):
            _, q_c = poly_divmod_fp(poly_mul_mod_m(col_res[c], inv_piv, p), h_mp, p)
            norm_cols.append(tuple(q_c[r] if r < len(q_c) else 0 for r in range(f_deg)))
        for r in range(f_deg):
            exp_rows.append(tuple(norm_cols[c][r] for c in range(d_cols)))
        if all(all(norm_cols[c][r] == 0 for r in range(1, f_deg)) for c in range(d_cols)):
            canon_rows.append(tuple(norm_cols[c][0] for c in range(d_cols)))
        else:
            is_canon = False
    return tuple(exp_rows), (tuple(canon_rows) if is_canon else None)


def local_twist_deletion_dets_mod_pk(ring, weights, h_twist, prec_k):
    """Exact f x f deletion determinants of twist-unit columns zeta_ell^{-h*w} mod p^prec_k."""
    p = ring.p
    mod = p ** prec_k
    out = {}
    for u_lbl, h_mp in ring.primes:
        f_deg = len(h_mp) - 1
        check(len(weights) == f_deg + 1, "need f+1 weights for f x f deletion determinants")
        h_lift, _ = hensel_lift_factor(ring.phi_ell, h_mp, p, prec_k)
        zp = [(1,) + (0,) * (f_deg - 1)]
        for _ in range(ring.ell - 1):
            _, rem = poly_divmod_monic_mod_m((0,) + zp[-1], h_lift, mod)
            zp.append(rem + (0,) * (f_deg - len(rem)))
        cols = [zp[(-h_twist * w) % ring.ell] for w in weights]
        dets = []
        for drop in range(f_deg + 1):
            sub = [[cols[c][r] for c in range(f_deg + 1) if c != drop] for r in range(f_deg)]
            dets.append(det_mod_pk(sub, p, prec_k))
        out[u_lbl] = tuple(dets)
    return out


# =============================================================================
# 4. Section 2: Inertia-Character Rigidity, O_E-CRT Classification, & Jumps
# =============================================================================

def verify_section_2_inertia_and_crt():
    # --- Part A: Four-prime F_27 (p=3, ell=26, [L:Q]=24) ---
    ff27 = FiniteFieldFpf(3, (1, 2, 0, 1), (0, 1, 0))
    check(ff27.q == 27 and ff27.trace_basis == (0, 0, 2) and ff27.pow_gen(13) == (2, 0, 0), "F_27 basis check")
    u27 = (1, 5, 7, 17)
    pf27 = tuple((u, ff27.frobenius_minpoly(ff27.pow_gen(-u))) for u in u27)
    check(
        pf27 == ((1, (1, 0, 2, 1)), (5, (1, 2, 1, 1)), (7, (1, 1, 2, 1)), (17, (1, 2, 0, 1))),
        "F_27 Stickelberger prime factors",
    )
    ring27 = CyclotomicRing(26, 3, pf27)
    check(ring27.deg_total == 24, "[L:Q] = 24 for F_27")

    # Full 25-weight Stickelberger valuation + leading-residue & inertia-character rigidity table
    g27_untw = {w: ring27.gauss_sum(ff27, w, 0) for w in range(1, 26)}
    n_stick_27 = ring27.verify_stickelberger_leading_residues(ff27, g27_untw)
    check(n_stick_27 == 100, f"expected 100 F_27 Stickelberger leading-residue checks, got {n_stick_27}")
    s3_tab, d_tab = {}, {}
    for w in range(1, 26):
        g_m1 = ring27.gauss_sum(ff27, w, 13)
        exp_m1 = g27_untw[w] if (w % 2 == 0) else ring27.scale_int(-1, g27_untw[w])
        check(g_m1 == exp_m1, f"F_27 inertia action at w={w}")
        for u in u27:
            _, sp, dw = stickelberger_base_p_data((u * w) % 26, 3, 3)
            s3_tab[(u, w)] = sp
            d_tab[(u, w)] = dw
            check((sp & 1) == (w & 1), "inertia parity congruence")
    check([s3_tab[(u, 5)] for u in u27] == [3, 5, 1, 3], "v(G_5) = (3,5,1,3)")
    check([s3_tab[(u, 7)] for u in u27] == [3, 1, 5, 3], "v(G_7) = (3,1,5,3)")
    check([s3_tab[(u, 8)] for u in u27] == [4, 4, 2, 2], "v(G_8) = (4,4,2,2)")
    check(d_tab[(1, 5)] == 2 and d_tab[(1, 7)] == 2 and d_tab[(17, 5)] == 2 and d_tab[(17, 7)] == 2, "leading D = 2")

    # Exhaustive check of all 228 equal-valuation colliding pairs (456 evaluations): even finite depth ONLY
    coll_pairs = 0
    for u in u27:
        for w1 in range(1, 26):
            for w2 in range(w1 + 1, 26):
                if s3_tab[(u, w1)] == s3_tab[(u, w2)]:
                    coll_pairs += 1
                    m_base = s3_tab[(u, w1)]
                    for comb in (ring27.add(g27_untw[w1], g27_untw[w2]), ring27.sub(g27_untw[w1], g27_untw[w2])):
                        vc = ring27.valuation_at_prime(comb, u)
                        if vc is not None:
                            check(vc >= m_base and (vc - m_base) % 2 == 0, "two-term jump must be even")
    check(coll_pairs == 228, f"expected 228 colliding pairs, got {coll_pairs}")

    # H_2(t) = G_5(t) - G_7(t) and H_3(t) = G_5(t) - G_7(t) + G_8(t) across all 26 twists + 52 Bareiss dets
    h2_tw, h3_tw = {}, {}
    for k in range(26):
        g5k = ring27.gauss_sum(ff27, 5, k)
        g7k = ring27.gauss_sum(ff27, 7, k)
        g8k = ring27.gauss_sum(ff27, 8, k)
        h2k = ring27.sub(g5k, g7k)
        h3k = ring27.add(h2k, g8k)
        h2_tw[k], h3_tw[k] = h2k, h3k
        is_f3 = k in (0, 13)
        p2 = ring27.valuation_profile(h2k)
        p3 = ring27.valuation_profile(h3k)
        check(p2 == ((5, 1, 1, 5) if is_f3 else (3, 1, 1, 3)), f"H_2 profile at k={k}")
        check(p3 == ((4, 1, 1, 2) if is_f3 else (3, 1, 1, 2)), f"H_3 profile at k={k}")
        # Inertia-class minimum principle on H_3 = H_odd + H_even
        p_even = ring27.valuation_profile(g8k)
        check(p3 == tuple(min(a, b) for a, b in zip(p2, p_even)), "inertia minimum principle on H_3")
        n2 = ring27.bareiss_norm_abs(h2k)
        n3 = ring27.bareiss_norm_abs(h3k)
        v2, c2 = vp_int(n2, 3)
        v3, c3 = vp_int(n3, 3)
        check(v2 == 3 * sum(p2) == (36 if is_f3 else 24), f"H_2 Bareiss v_3 at k={k}")
        check(v3 == 3 * sum(p3) == (24 if is_f3 else 21), f"H_3 Bareiss v_3 at k={k}")
        if k == 0:
            check(c2 == 4_826_809 and c3 == 3_088_535_151_547, "exact k=0 cofactors for H_2, H_3")
        elif k == 1:
            check(c2 == 1_333_491_289 and c3 == 2_604_495_128_119, "exact k=1 cofactors for H_2, H_3")

    # Universal Frobenius-orbit arbitrary-depth jumps H_h(t) = G_5(t) + (3^h - 1)*G_15(t) & infinite cancellation
    g15_0 = g27_untw[15]
    g15_1 = ring27.gauss_sum(ff27, 15, 1)
    check(ring27.valuation_at_prime(ring27.sub(g27_untw[5], g15_0), 1) is None, "exact infinite cancellation G_5(1) - G_15(1) = 0")
    check(ring27.valuation_at_prime(ring27.sub(ring27.gauss_sum(ff27, 5, 1), g15_1), 1) == 3, "G_5(alpha) - G_15(alpha) nonzero")
    for h_orb in (1, 2, 3):
        h_orb_0 = ring27.add(g27_untw[5], ring27.scale_int((3 ** h_orb) - 1, g15_0))
        h_orb_1 = ring27.add(ring27.gauss_sum(ff27, 5, 1), ring27.scale_int((3 ** h_orb) - 1, g15_1))
        check(
            ring27.valuation_profile(h_orb_0) == tuple(v + 2 * h_orb for v in (3, 5, 1, 3))
            and ring27.valuation_profile(h_orb_1) == (3, 5, 1, 3),
            f"uniform all-prime Frobenius-orbit jump h={h_orb}",
        )

    # Prime-field f=1 twist-invariance & unique-minimum control over F_7 (ell=6, p=7, two primes above 7 in Q(zeta_6))
    ff7 = FiniteFieldFpf(7, (0, 1), (3,))
    ring7 = CyclotomicRing(6, 7, ((1, (2, 1)), (5, (4, 1))))
    n_stick_7 = ring7.verify_stickelberger_leading_residues(ff7)
    check(n_stick_7 == 10, f"expected 10 F_7 Stickelberger leading-residue checks, got {n_stick_7}")
    for k_t in range(6):
        g1_7 = ring7.gauss_sum(ff7, 1, k_t)
        g2_7 = ring7.gauss_sum(ff7, 2, k_t)
        check(ring7.valuation_profile(ring7.add(g1_7, g2_7)) == (1, 4), f"F_7 twist-invariant unique min at k={k_t}")

    # Local b_1 mod 27 witnesses for H_2(1) at P_1 and P_17, and arbitrary same-inertia cross-orbit jumps h=1,2,3
    b1_h2 = ring27.to_pi_basis(h2_tw[0])[1]
    for u_col, want_rem in ((1, (9, 0, 0)), (17, (18, 0, 0))):
        H_27, _ = hensel_lift_factor(ring27.phi_ell, ring27.prime_map[u_col], 3, 3)
        _, rem = poly_divmod_monic_mod_m(b1_h2, H_27, 27)
        check(rem + (0,) * (3 - len(rem)) == want_rem, f"local b_1 mod 27 at P_{u_col}")
    pi_g5 = ring27.to_pi_basis(g27_untw[5])[1]
    pi_g7 = ring27.to_pi_basis(g27_untw[7])[1]
    h_p1 = ring27.prime_map[1]
    for h_depth in (1, 2, 3):
        mod_n = 3 ** (h_depth + 2)
        H_lift, _ = hensel_lift_factor(ring27.phi_ell, h_p1, 3, h_depth + 2)
        _, r5 = poly_divmod_monic_mod_m(pi_g5, H_lift, mod_n)
        _, r7 = poly_divmod_monic_mod_m(pi_g7, H_lift, mod_n)
        check(all(c % 3 == 0 for c in r5) and all(c % 3 == 0 for c in r7), f"F_27 b_1 divisible by 3 at h={h_depth}")
        u5 = tuple(c // 3 for c in r5)
        u7 = tuple(c // 3 for c in r7)
        H_h1, _ = hensel_lift_factor(ring27.phi_ell, h_p1, 3, h_depth + 1)
        inv_u7 = poly_inv_mod_H_pN(u7, H_h1, h_p1, 3, h_depth + 1)
        mod_h1 = 3 ** (h_depth + 1)
        _, R_mod = poly_divmod_monic_mod_m(poly_mul_mod_m(u5, inv_u7, mod_h1), H_h1, mod_h1)
        c_h = poly_sub_mod_m((3 ** h_depth,), R_mod, mod_h1)
        H_jump = ring27.add(g27_untw[5], ring27.scale_unramified(c_h, g27_untw[7]))
        check(ring27.valuation_at_prime(H_jump, 1) == 3 + 2 * h_depth, f"cross-orbit jump h={h_depth}")

    # Negative controls on H_3: 3*G_8 reverts jump to +2; Galois shift 21*w moves +1 jump to P_5
    h3_3g8_0 = ring27.add(h2_tw[0], ring27.scale_int(3, g27_untw[8]))
    h3_3g8_1 = ring27.add(h2_tw[1], ring27.scale_int(3, ring27.gauss_sum(ff27, 8, 1)))
    check(ring27.valuation_profile(h3_3g8_0) == (5, 1, 1, 4) and ring27.valuation_profile(h3_3g8_1) == (3, 1, 1, 3), "3*G_8 control")
    h3_p5_0 = ring27.add(ring27.sub(ring27.gauss_sum(ff27, (5 * 21) % 26, 0), ring27.gauss_sum(ff27, (7 * 21) % 26, 0)), ring27.gauss_sum(ff27, (8 * 21) % 26, 0))
    h3_p5_1 = ring27.add(ring27.sub(ring27.gauss_sum(ff27, (5 * 21) % 26, 1), ring27.gauss_sum(ff27, (7 * 21) % 26, 1)), ring27.gauss_sum(ff27, (8 * 21) % 26, 1))
    vp0, vp1 = ring27.valuation_profile(h3_p5_0), ring27.valuation_profile(h3_p5_1)
    check(vp0[1] - vp1[1] == 1 and all(vp0[i] == vp1[i] for i in (0, 2, 3)), "Galois prime shift to P_5")

    # Explicit O_E-CRT interpolation for all 5 F_27 targets via D_u(X) = prod_{v != u} h_v^4 mod 3^5
    mod_3_5 = 3 ** 5
    D_f27 = {}
    for u in u27:
        D = (1,)
        for v_i, h_v in pf27:
            if v_i != u:
                for _ in range(4):
                    D = poly_mul_mod_m(D, h_v, mod_3_5)
        D_f27[u] = D
    targets_crt = (
        ((5, 1, 1, 3), (5, 7, 5, 5), 30),
        ((7, 1, 1, 3), (5, 7, 5, 5), 36),
        ((5, 1, 1, 7), (5, 7, 5, 5), 42),
        ((4, 1, 1, 4), (8, 7, 5, 8), 30),
        ((4, 1, 1, 2), (8, 7, 5, 8), 24),
    )
    for tgt, w_tup, want_v3 in targets_crt:
        H_T = ring27.zero_elem()
        for idx, u in enumerate(u27):
            w_u = w_tup[idx]
            diff_t = tgt[idx] - s3_tab[(u, w_u)]
            check(diff_t >= 0 and diff_t % 2 == 0, f"CRT shift nonnegative even for {tgt} at u={u}")
            shift = diff_t // 2
            c_u = tuple(((3 ** shift) * c) % mod_3_5 for c in D_f27[u])
            H_T = ring27.add(H_T, ring27.scale_unramified(c_u, g27_untw[w_u]))
        check(ring27.valuation_profile(H_T) == tgt, f"CRT target {tgt}")
        n_T = ring27.bareiss_norm_abs(H_T)
        check(vp_int(n_T, 3)[0] == want_v3, f"CRT Bareiss v_3 for {tgt}")
        if tgt == (5, 1, 1, 3):
            check(
                n_T == 51368351089382879098467759217632248601267907899865086439277768466324058463294251145417001,
                "exact 89-digit norm for F_27 CRT target (5,1,1,3)",
            )

    # Rational Galois involution tau_{-1} & universal 2-weight rule vs 3-weight repair
    G5, G7, G17 = g27_untw[5], g27_untw[7], g27_untw[17]
    check(ring27.galois_tau(-1, G5) == G7 and ring27.galois_tau(-1, G7) == G5, "tau_{-1} swaps G_5 <-> G_7")
    check(ring27.galois_tau(-1, h2_tw[0]) == ring27.scale_int(-1, h2_tw[0]), "tau_{-1}(H_2) = -H_2")
    for b_val, want_p in ((-1, (5, 1, 1, 5)), (2, (7, 1, 1, 5)), (-4, (5, 1, 1, 9)), (5, (5, 1, 1, 7)), (-7, (11, 1, 1, 5))):
        check(ring27.valuation_profile(ring27.add(G5, ring27.scale_int(b_val, G7))) == want_p, f"G_5 + {b_val}G_7")
    pairs_cnt = 0
    for a_i in range(-5, 6):
        for b_i in range(-5, 6):
            if a_i == 0 and b_i == 0:
                continue
            Hab = ring27.add(ring27.scale_int(a_i, G5), ring27.scale_int(b_i, G7))
            prof = ring27.valuation_profile(Hab)
            n_3 = vp_int(gcd(abs(a_i), abs(b_i)), 3)[0]
            scale_3 = 3 ** n_3
            check(a_i % scale_3 == 0 and b_i % scale_3 == 0, f"3^n divides ({a_i},{b_i})")
            a0, b0 = a_i // scale_3, b_i // scale_3
            want_min = 3 + 2 * n_3 + (2 if (a0 + b0) % 3 == 0 else 0)
            check(min(prof[0], prof[3]) == want_min, f"scaled 2-weight rule at ({a_i},{b_i})")
            check(prof not in ((5, 1, 1, 3), (7, 1, 1, 3)), f"forbidden 2-weight rational profile at ({a_i},{b_i})")
            pairs_cnt += 1
    check(pairs_cnt == 120, "120 nonzero pairs in [-5,5]^2")
    h3w_a = ring27.add(ring27.sub(G5, G7), ring27.scale_int(3, G17))
    h3w_b = ring27.add(ring27.add(G5, ring27.scale_int(2, G7)), ring27.scale_int(3, G17))
    check(ring27.valuation_profile(h3w_a) == (5, 1, 1, 3) and ring27.valuation_profile(h3w_b) == (7, 1, 1, 3), "3-weight Z repair")
    check(vp_int(ring27.bareiss_norm_abs(h3w_a), 3) == (30, 7212549413161), "h3w_a Bareiss")
    check(vp_int(ring27.bareiss_norm_abs(h3w_b), 3) == (36, 51520374361), "h3w_b Bareiss")

    # --- Part B: Four simultaneous p=5 jumps over F_25 (ell=24, [L:Q]=32) & composite-ell support-3 obstruction ---
    ff25 = FiniteFieldFpf(5, (2, 0, 1), (1, 1))
    u25 = (1, 7, 13, 19)
    pf25 = tuple((u, ff25.frobenius_minpoly(ff25.pow_gen(-u))) for u in u25)
    check(pf25 == ((1, (2, 1, 1)), (7, (3, 2, 1)), (13, (2, 4, 1)), (19, (3, 3, 1))), "F_25 prime factors")
    ring25 = CyclotomicRing(24, 5, pf25)
    check(ring25.deg_total == 32, "[L:Q] = 32 for F_25")
    g25 = {w: ring25.gauss_sum(ff25, w, 0) for w in range(1, 24)}
    n_stick_25 = ring25.verify_stickelberger_leading_residues(ff25, g25)
    check(n_stick_25 == 92, f"expected 92 F_25 Stickelberger leading-residue checks, got {n_stick_25}")

    # Permanent regression check for Theorem 1(2) least-index j_* Laurent-layer rule:
    # At P_1 over F_25, H = G_2 + 2*G_6 + G_3 + G_4 has m_0=2, v_{P_1}(G_2+2*G_6)=6, v_{P_1}(G_3)=3, v_{P_1}(G_4)=4,
    # so both raw layers j=1 (depth 3) and j=2 (depth 4) survive and the least index j_*=1 gives v_{P_1}(H)=3 (not 4).
    coll_26 = ring25.add(g25[2], ring25.scale_int(2, g25[6]))
    check(
        ring25.valuation_at_prime(g25[2], 1) == 2
        and ring25.valuation_at_prime(g25[6], 1) == 2
        and ring25.valuation_at_prime(coll_26, 1) == 6
        and ring25.valuation_at_prime(g25[3], 1) == 3
        and ring25.valuation_at_prime(g25[4], 1) == 4,
        "F_25 multi-layer regression term valuations at P_1",
    )
    h_multilayer = ring25.add(coll_26, ring25.add(g25[3], g25[4]))
    check(ring25.valuation_at_prime(h_multilayer, 1) == 3, "F_25 least-index j_*=1 regression: v_{P_1}(G_2+2G_6+G_3+G_4) == 3")
    # General odd-p sharpness example at p=5 (f=2, ell=24, t=1): G_1(1) - G_5(1) + G_2(1) == G_2(1) jumps 1 -> 2 at P_1
    h_sharp5 = ring25.add(ring25.sub(g25[1], g25[5]), g25[2])
    check(
        ring25.valuation_at_prime(g25[1], 1) == 1
        and ring25.valuation_at_prime(g25[5], 1) == 1
        and h_sharp5 == g25[2]
        and ring25.valuation_at_prime(h_sharp5, 1) == 2,
        "odd-p 3-term sharpness example G_1 - G_5 + G_2 == G_2 at p=5",
    )

    def get_gu(u, w_loc):
        return g25[(w_loc * pow(u, -1, 24)) % 24]

    J_terms = {}
    aux_by_u = {1: 3, 7: 4, 13: 9, 19: None}
    for u in u25:
        gu2, gu6 = get_gu(u, 2), get_gu(u, 6)
        check(ring25.valuation_at_prime(gu2, u) == 2 and ring25.valuation_at_prime(gu6, u) == 2, "F_25 floor 2")
        coll = ring25.add(gu2, ring25.scale_int(2, gu6))
        check(ring25.valuation_at_prime(coll, u) == 6, "F_25 equal-floor +4 jump")
        J_terms[u] = coll if aux_by_u[u] is None else ring25.add(coll, get_gu(u, aux_by_u[u]))
    H_star = ring25.zero_elem()
    for u in u25:
        D_u = (1,)
        for v_i, h_v in pf25:
            if v_i != u:
                for _ in range(2):
                    D_u = poly_mul_mod_m(D_u, h_v, 125)
        H_star = ring25.add(H_star, ring25.scale_unramified(D_u, J_terms[u]))
    check(ring25.valuation_profile(H_star) == (3, 4, 5, 6), "F_25 H_* hits (3,4,5,6)")
    n_star = ring25.bareiss_norm_abs(H_star)
    check(
        n_star == 7897656733168366186895885386150648413605394479429505050438743288941476276772704134360537864267826080322265625,
        "exact 109-digit 32x32 Bareiss norm of F_25 H_*",
    )
    check(vp_int(n_star, 5)[0] == 36, "v_5(|N(H_*)|) = 36")

    # Composite-ell=24, p=5 rational support-3 obstruction at T = (5, 6, 6, 6)
    check(count_lattice_realizations(ring25, (g25[1], g25[2]), (5, 6, 6, 6))[0] == 0, "{1,2} forbids (5,6,6,6)")
    profs25 = {w: ring25.valuation_profile(g25[w]) for w in range(1, 24)}
    for w in range(1, 24):
        for idx_u, u in enumerate(u25):
            check(profs25[w][idx_u] % 4 == (u * w) % 4, "F_25 inertia law v_{P_u}(G_w) === u*w (mod 4)")
        if w % 4 == 2:
            check(profs25[w] in ((2, 6, 2, 6), (6, 2, 6, 2)), f"F_25 class-2 profile for w={w}")
    # Verify across all C(23,2) = 253 pairs that NO 2-weight Z-combination realizes (5,6,6,6):
    # Inertia pruning leaves 36 pairs with {w1 mod 4, w2 mod 4} == {1, 2}, verified via exact SNF.
    pair_cnt_25 = 0
    snf_cnt_25 = 0
    for w1, w2 in combinations(range(1, 24), 2):
        pair_cnt_25 += 1
        r1, r2 = w1 % 4, w2 % 4
        if {r1, r2} == {1, 2}:
            snf_cnt_25 += 1
            c_pair, _ = count_lattice_realizations(ring25, (g25[w1], g25[w2]), (5, 6, 6, 6))
            check(c_pair == 0, f"2-weight pair ({w1},{w2}) unexpectedly realized (5,6,6,6)")
    check(pair_cnt_25 == 253 and snf_cnt_25 == 36, "253 F_25 weight pairs classified (36 inertia-surviving SNF checks)")
    D_25 = poly_mul_int((2, 1, 1), (2, 4, 1))
    check(D_25 == (4, 10, 8, 5, 1), "exact integer polynomial (X^2+X+2)(X^2+4X+2)")
    H_ur = ring25.add(ring25.scale_int(5, g25[1]), ring25.scale_unramified(D_25, g25[2]))
    check(ring25.valuation_profile(H_ur) == (5, 6, 6, 6), "O_E witness H_ur for (5,6,6,6)")
    check(vp_int(ring25.bareiss_norm_abs(H_ur), 5) == (46, 778745567160260965441), "H_ur Bareiss")
    H_Z = ring25.add(ring25.scale_int(5, g25[1]), ring25.add(g25[2], ring25.scale_int(2, g25[6])))
    check(ring25.valuation_profile(H_Z) == (5, 6, 6, 6), "minimal Z witness H_Z = 5G_1 + G_2 + 2G_6")
    check(vp_int(ring25.bareiss_norm_abs(H_Z), 5) == (46, 4557097789696), "H_Z Bareiss")
    return (
        f"F_27 ({n_stick_27} Stickelberger, {coll_pairs} pairs, 52x24x24 Bareiss, {len(targets_crt)} CRT, {pairs_cnt} Z-pairs) "
        f"+ F_7 ({n_stick_7} Stickelberger) + F_25 ({n_stick_25} Stickelberger, multi-layer reg, H_* 32x32 Bareiss, {pair_cnt_25}-pair/{snf_cnt_25}-SNF)",
        n_stick_27 + n_stick_7 + n_stick_25,
    )


# =============================================================================
# 5. Section 3: Integral-Axis Saturation, Separations, & Intermediate d_min = 5
# =============================================================================

def verify_section_3_integral_axis_and_separations():
    # --- Part A: SNF inclusion-exclusion & F_27 canonical GL_4(Z_3) saturation ---
    ff27 = FiniteFieldFpf(3, (1, 2, 0, 1), (0, 1, 0))
    u27 = (1, 5, 7, 17)
    pf27 = tuple((u, ff27.frobenius_minpoly(ff27.pow_gen(-u))) for u in u27)
    ring27 = CyclotomicRing(26, 3, pf27)
    g27 = {w: ring27.gauss_sum(ff27, w, 0) for w in (1, 5, 7, 17)}

    cnt_ie, m_ie = count_lattice_realizations(ring27, (g27[5], g27[7]), (3, 1, 1, 3))
    brute = 0
    for a in range(9):
        for b in range(9):
            el = ring27.add(ring27.scale_int(a, g27[5]), ring27.scale_int(b, g27[7]))
            if not ring27.is_zero(el) and ring27.valuation_profile(el) == (3, 1, 1, 3):
                brute += 1
    check(m_ie == 2 and cnt_ie == brute == 18, "SNF IE == brute force == 18 on F_27 {5,7}")
    check(count_lattice_realizations(ring27, (g27[5], g27[7], g27[17]), (3, 3, 3, 3))[0] == 0, "3-weight {5,7,17} forbids (3,3,3,3)")

    gs4 = (g27[1], g27[7], g27[5], g27[17])
    _, a4_canon = compute_local_normalized_matrix_mod_p(ring27, gs4)
    check(a4_canon == ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)), "F_27 4-weight A mod 3 == I_4")
    h_3333 = ring27.scale_int(3, ring27.add(ring27.add(g27[1], g27[5]), ring27.add(g27[7], g27[17])))
    check(ring27.valuation_profile(h_3333) == (3, 3, 3, 3) and vp_int(ring27.bareiss_norm_abs(h_3333), 3)[0] == 36, "F_27 (3,3,3,3)")
    # Synthesize primitive (7, 1, 5, 3) via local 4x4 ratio matrix A mod 3^4 = 81
    mod81 = 81
    a4_81 = []
    pi_gs4 = [ring27.to_pi_basis(g)[1] for g in gs4]
    for i_p, (_, h_mp) in enumerate(ring27.primes):
        h_l5, _ = hensel_lift_factor(ring27.phi_ell, h_mp, 3, 5)
        _, piv_r = poly_divmod_monic_mod_m(pi_gs4[i_p], h_l5, 243)
        inv_piv = poly_inv_mod_H_pN(piv_r, h_l5, h_mp, 3, 5)
        row_i = []
        for col in range(4):
            _, rc = poly_divmod_monic_mod_m(pi_gs4[col], h_l5, 243)
            _, q_c = poly_divmod_monic_mod_m(poly_mul_mod_m(rc, inv_piv, mod81), h_l5, mod81)
            check(len(q_c) == 1, "F_27 canonical ratio lies in Z_3")
            row_i.append(q_c[0] % mod81)
        a4_81.append(row_i)
    c_7153 = solve_mod_pk_unit_det(a4_81, (27, 1, 9, 3), 3, 4)
    check(any(c % 3 != 0 for c in c_7153), "(7,1,5,3) coefficients primitive")
    h_7153 = ring27.zero_elem()
    for ci, gi in zip(c_7153, gs4):
        h_7153 = ring27.add(h_7153, ring27.scale_int(ci, gi))
    check(ring27.valuation_profile(h_7153) == (7, 1, 5, 3) and vp_int(ring27.bareiss_norm_abs(h_7153), 3)[0] == 48, "F_27 primitive (7,1,5,3)")

    # --- Part B: F_16 separations & intermediate witness W_5 = (1, 2, 4, 8, 7) ---
    ff16 = FiniteFieldFpf(2, (1, 1, 0, 0, 1))
    pf16 = tuple((u, ff16.frobenius_minpoly(ff16.pow_gen(-u))) for u in (1, 7))
    check(pf16 == ((1, (1, 0, 0, 1, 1)), (7, (1, 1, 0, 0, 1))), "F_16 Stickelberger prime factors")
    ring16 = CyclotomicRing(15, 2, pf16)
    n_stick_16 = ring16.verify_stickelberger_leading_residues(ff16)
    check(n_stick_16 == 28, f"expected 28 F_16 Stickelberger leading-residue checks, got {n_stick_16}")

    # Canonical Frobenius invariance vs twisted non-invariance
    for w in range(1, 15):
        check(ring16.gauss_sum(ff16, w, 0) == ring16.gauss_sum(ff16, (2 * w) % 15, 0), "F_16 canonical G_w == G_{2w}")
    check(ring16.gauss_sum(ff16, 1, 1) != ring16.gauss_sum(ff16, 2, 1), "twisted G_1^(1) != G_2^(1)")

    # Counterexample A: h=1, {3, 5}
    g3_1, g5_1 = ring16.gauss_sum(ff16, 3, 1), ring16.gauss_sum(ff16, 5, 1)
    check(ring16.valuation_profile(g3_1) == (2, 2) and ring16.valuation_profile(g5_1) == (2, 2), "{3,5} profiles")
    check(count_lattice_realizations(ring16, (g3_1, g5_1), (2, 3))[0] == 0, "Counterexample A N(2,3)=0")
    check(ring16.bareiss_norm_abs(ring16.add(g3_1, g5_1)) == 65536, "Counterexample A Bareiss norm 65536")

    # Counterexample B: h=1, {1, 7} finite success N(2,3)=8 YET non-saturation N(1,4)=0
    g1_1, g7_1 = ring16.gauss_sum(ff16, 1, 1), ring16.gauss_sum(ff16, 7, 1)
    check(ring16.valuation_profile(g1_1) == (1, 3) and ring16.valuation_profile(g7_1) == (3, 1), "{1,7} profiles")
    check(count_lattice_realizations(ring16, (g1_1, g7_1), (2, 3)) == (8, 4), "Counterexample B N(2,3)=8 at M=4")
    check(ring16.bareiss_norm_abs(ring16.add(g1_1, g7_1)) == 952576, "Counterexample B Bareiss norm 952576")
    for imp_t in ((1, 4), (1, 5), (5, 1)):
        check(count_lattice_realizations(ring16, (g1_1, g7_1), imp_t)[0] == 0, f"Counterexample B fails {imp_t}")

    # Twisted separation witness h=5, {1, 7, 2}: saturation WITHOUT 8D module surjectivity (rank 3 < 8)
    elems_h5 = tuple(ring16.gauss_sum(ff16, w, 5) for w in (1, 7, 2))
    a_h5_exp, a_h5_canon = compute_local_normalized_matrix_mod_p(ring16, elems_h5)
    check(a_h5_canon is None and len(a_h5_exp) == 8 and fp_matrix_rank(a_h5_exp, 2) == 3, "h=5 {1,7,2} non-canonical rank 3 < 8")
    _, a_h5_17 = compute_local_normalized_matrix_mod_p(ring16, elems_h5[:2])
    check(a_h5_17 == ((1, 0), (0, 1)), "h=5 {1,7} canonical I_2")
    check(count_lattice_realizations(ring16, elems_h5[:2], (1, 4)) == (32, 5), "h=5 {1,7} N(1,4)=32")
    check(count_lattice_realizations(ring16, elems_h5[:2], (4, 1)) == (32, 5), "h=5 {1,7} N(4,1)=32")

    # Complete fg=8 GL_8(Z_2) twisted witness h=7, W_8 = (1,2,4,8,7,14,13,11) & explicit (1,4)/(4,1) solves
    elems_8 = tuple(ring16.gauss_sum(ff16, w, 7) for w in (1, 2, 4, 8, 7, 14, 13, 11))
    a_8_exp, a_8_canon = compute_local_normalized_matrix_mod_p(ring16, elems_8)
    check(a_8_canon is None and len(a_8_exp) == 8 and fp_matrix_rank(a_8_exp, 2) == 8, "h=7 W_8 in GL_8(Z_2)")
    rows_8 = []
    for _, h_mp in ring16.primes:
        hl6, _ = hensel_lift_factor(ring16.phi_ell, h_mp, 2, 6)
        crems = []
        for el in elems_8:
            _, rm = poly_divmod_monic_mod_m(el[0], hl6, 64)
            check(all((c & 1) == 0 for c in rm), "W_8 Gauss sum divisible by 2")
            crems.append(tuple(((rm[ci] if ci < len(rm) else 0) >> 1) % 32 for ci in range(4)))
        for ci in range(4):
            rows_8.append(tuple(crems[wi][ci] for wi in range(8)))
    for tgt_8, rhs_8 in (((1, 4), (1, 0, 0, 0, 8, 0, 0, 0)), ((4, 1), (8, 0, 0, 0, 1, 0, 0, 0))):
        c8 = solve_mod_pk_unit_det(rows_8, rhs_8, 2, 5)
        comb8 = ring16.zero_elem()
        for cw, el in zip(c8, elems_8):
            comb8 = ring16.add(comb8, ring16.scale_int(cw, el))
        check(ring16.valuation_profile(comb8) == tgt_8, f"W_8 explicit realization {tgt_8}")

    # Synthetic residue-vs.-integral counterexample over O_1 x O_2 with O_i = Z_2[alpha]/(alpha^2+alpha+1):
    # Explicitly construct columns in basis (1, alpha) at each coordinate: a_1=(1,2*alpha), a_2=(0,1), a_3=(0,alpha)
    synth_cols = (
        ((1, 0), (0, 2)),  # a_1 = (1, 2*alpha)
        ((0, 0), (1, 0)),  # a_2 = (0, 1)
        ((0, 0), (0, 1)),  # a_3 = (0, alpha)
    )

    def _synth_block(col_indices, coord_idx):
        return tuple(tuple(synth_cols[c][coord_idx][r] for c in col_indices) for r in (0, 1))

    # Subset {a_1, a_2}: nontrivial mod-2 kernel in B_1 = A_2({a_1, a_2}), yet det(B_1) = -2 != 0 (no integral kernel)
    b1_12 = _synth_block((0, 1), 1)
    a1_12 = _synth_block((0, 1), 0)
    check(b1_12 == ((0, 1), (2, 0)) and a1_12 == ((1, 0), (0, 0)), "synthetic {a_1, a_2} block matrices")
    check(fp_matrix_rank(b1_12, 2) == 1, "synthetic mod-2 kernel nontrivial")
    check(det_mod_pk(b1_12, 2, 10) == 1022, "synthetic det(B_1) = -2 === 1022 mod 1024")
    for x1 in range(64):
        for x2 in range(64):
            c1 = tuple((x1 * synth_cols[0][0][r] + x2 * synth_cols[1][0][r]) % 64 for r in (0, 1))
            c2 = tuple((x1 * synth_cols[0][1][r] + x2 * synth_cols[1][1][r]) % 64 for r in (0, 1))
            if any((v & 1) == 1 for v in c1):
                check(c2 != (0, 0), "synthetic {a_1, a_2} mod-64 unit-axis exclusion")
    # Adjoining a_3 = (0, alpha): {a_1, a_3} realizes exact axes (1,0) = a_1 - 2*a_3 and (0,alpha) = a_3
    ax1_13 = tuple(tuple(synth_cols[0][j][r] - 2 * synth_cols[2][j][r] for r in (0, 1)) for j in (0, 1))
    check(ax1_13 == ((1, 0), (0, 0)) and synth_cols[2] == ((0, 0), (0, 1)), "synthetic {a_1, a_3} exact unit axes")
    # Subset {a_2, a_3} has identically zero coordinate-1 block A_1({a_2, a_3}), so it fails saturation
    a1_23 = _synth_block((1, 2), 0)
    check(all(v == 0 for row in a1_23 for v in row), "synthetic {a_2, a_3} has zero coordinate-1 block")
    # Every singleton has a block vanishing modulo 2, confirming d_min({a_1, a_2, a_3}) = 2
    for idx_s in range(3):
        blk0, blk1 = _synth_block((idx_s,), 0), _synth_block((idx_s,), 1)
        check(
            all((v & 1) == 0 for row in blk0 for v in row) or all((v & 1) == 0 for row in blk1 for v in row),
            f"synthetic singleton {idx_s} cannot saturate",
        )

    # Genuine intermediate witness h=7, W_5 = (1, 2, 4, 8, 7): 2 = g < d_min = 5 < fg = 8
    w5 = (1, 2, 4, 8, 7)
    elems_5 = tuple(ring16.gauss_sum(ff16, w, 7) for w in w5)
    check(tuple(ring16.valuation_profile(e) for e in elems_5) == ((1, 3), (1, 3), (1, 3), (1, 3), (3, 1)), "W_5 profiles")
    a5_exp, a5_canon = compute_local_normalized_matrix_mod_p(ring16, elems_5)
    check(a5_canon is None and fp_matrix_rank(a5_exp, 2) == 5, "W_5 expanded F_2-rank 5")
    for drop in range(5):
        sub4 = elems_5[:drop] + elems_5[drop + 1 :]
        for tgt in ((7, 1), (1, 10), (10, 1)):
            check(count_lattice_realizations(ring16, sub4, tgt)[0] == 0, f"W_5 drop {drop} fails {tgt}")
    dets_w5 = local_twist_deletion_dets_mod_pk(ring16, w5, 7, 10)
    check(dets_w5[1] == (622, 406, 1021, 217, 617) and dets_w5[7] == (405, 623, 1021, 807, 400), "W_5 10 Hensel dets mod 1024")
    check(all(d != 0 for d in dets_w5[1]) and all(d != 0 for d in dets_w5[7]), "all 10 W_5 dets nonzero mod 1024")
    check((dets_w5[1][4] & 1) == 1 and v2_int(dets_w5[7][4]) == 4, "Delta_7^(1) odd, v_2(Delta_7^(7)) = 4")

    # Construct explicit Z^5 realizations of (4,1), (7,1), (1,4), (1,7)
    h1_lift, _ = hensel_lift_factor(ring16.phi_ell, ring16.prime_map[1], 2, 8)
    cols_u1 = []
    for el in elems_5:
        _, r1 = poly_divmod_monic_mod_m(el[0], h1_lift, 256)
        check(all(c % 2 == 0 for c in r1), "W_5 Gauss sum divisible by 2 at P_1")
        cols_u1.append(tuple(((r1[ci] if ci < len(r1) else 0) // 2) % 128 for ci in range(4)))
    mat4 = tuple(tuple(cols_u1[c][r] for c in range(4)) for r in range(4))
    for tgt_v1, delta in ((4, 8), (7, 64)):
        rhs_u1 = tuple(((delta if r == 0 else 0) - cols_u1[4][r]) % 128 for r in range(4))
        coeffs = solve_mod_pk_unit_det(mat4, rhs_u1, 2, 7) + (1,)
        comb = ring16.zero_elem()
        for cw, el in zip(coeffs, elems_5):
            comb = ring16.add(comb, ring16.scale_int(cw, el))
        check(ring16.valuation_profile(comb) == (tgt_v1, 1), f"W_5 explicit Z^5 realization ({tgt_v1},1)")

    h7_11, _ = hensel_lift_factor(ring16.phi_ell, ring16.prime_map[7], 2, 11)
    _, rg1 = poly_divmod_monic_mod_m(ring16.gauss_sum(ff16, 1, 0)[0], h7_11, 2048)
    _, rg7 = poly_divmod_monic_mod_m(ring16.gauss_sum(ff16, 7, 0)[0], h7_11, 2048)
    check(len(rg1) == 1 and len(rg7) == 1 and rg1[0] % 2 == 0 and rg7[0] % 2 == 0, "F_16 canonical scalars divisible by 2 at P_7")
    s1_7, s5_7 = (rg1[0] // 2) % 1024, (rg7[0] // 2) % 1024
    ratio_s = (s1_7 * pow(s5_7, -1, 1024)) % 1024
    d7 = dets_w5[7]
    x_p1 = (d7[0], (-d7[1]) % 1024, d7[2], (-d7[3]) % 1024, (ratio_s * d7[4]) % 1024)
    axis_p1 = ring16.zero_elem()
    for cw, el in zip(x_p1, elems_5):
        axis_p1 = ring16.add(axis_p1, ring16.scale_int(cw, el))
    p_ax = ring16.valuation_profile(axis_p1)
    check(p_ax[0] == 1 and p_ax[1] >= 11, "W_5 cofactor vector kills P_7 >= 11 while keeping P_1 = 1")
    for tgt_v7, sh in ((4, 8), (7, 64)):
        comb = ring16.add(axis_p1, ring16.scale_int(sh, elems_5[4]))
        check(ring16.valuation_profile(comb) == (1, tgt_v7), f"W_5 explicit Z^5 realization (1,{tgt_v7})")

    return (
        f"F_27 GL_4(Z_3) + F_16 ({n_stick_16} Stickelberger, {{1,7}} non-sat, {{1,7,2}} rank 3<8 sep, GL_8, explicit synthetic det=-2, W_5 d_min=5)",
        n_stick_16,
    )


# =============================================================================
# 6. Section 4: Complete F_16 Spectrum, Non-Matroidality, & F_64 Witness J_11
# =============================================================================

def _ker_basis_mod2_from_4xk(cols, work_prec, max_total_v=16):
    """Exact tracked-precision Z_2-kernel basis mod 2 for a 4 x k matrix over Z/2^{work_prec}Z."""
    k = len(cols)
    cur_prec = work_prec
    cur_mod = 1 << cur_prec
    total_piv_v = 0
    a = [[cols[c][r] % cur_mod for c in range(k)] for r in range(4)]
    u = [[1 if i == j else 0 for j in range(k)] for i in range(k)]
    piv_c = 0
    for r in range(4):
        if piv_c >= k:
            break
        best_c = -1
        best_v = None
        for c in range(piv_c, k):
            val = a[r][c] % cur_mod
            if val:
                v = (val & -val).bit_length() - 1
                if best_v is None or v < best_v:
                    best_v = v
                    best_c = c
        if best_c == -1:
            continue
        check(total_piv_v + best_v <= max_total_v, "pivot valuation exceeded Vandermonde-Hadamard cap 16")
        if best_c != piv_c:
            for rr in range(4):
                a[rr][piv_c], a[rr][best_c] = a[rr][best_c], a[rr][piv_c]
            for rr in range(k):
                u[rr][piv_c], u[rr][best_c] = u[rr][best_c], u[rr][piv_c]
        pv = a[r][piv_c]
        new_prec = cur_prec - best_v
        check(new_prec > max_total_v, "insufficient remaining bit precision")
        new_mod = 1 << new_prec
        mask_v = (1 << best_v) - 1
        check((pv & mask_v) == 0, "pivot divisible by 2^best_v")
        inv_odd = pow(pv >> best_v, -1, new_mod)
        for c in range(piv_c + 1, k):
            vc = a[r][c]
            if vc:
                check((vc & mask_v) == 0, "elimination entry divisible by 2^best_v")
                q = ((vc >> best_v) * inv_odd) % new_mod
                a[r][c] = 0
                for rr in range(r + 1, 4):
                    a[rr][c] = (a[rr][c] - q * a[rr][piv_c]) % new_mod
                if q & 1:
                    for rr in range(k):
                        u[rr][c] ^= u[rr][piv_c]
            else:
                for rr in range(r + 1, 4):
                    a[rr][c] %= new_mod
        total_piv_v += best_v
        cur_prec = new_prec
        cur_mod = new_mod
        piv_c += 1
    return tuple(tuple(u[rr][c] & 1 for rr in range(k)) for c in range(piv_c, k))


def _saturates_f16(sub, col1, col7, col1_m2, col7_m2, work_prec):
    k7 = _ker_basis_mod2_from_4xk(tuple(col7[w] for w in sub), work_prec)
    ok1 = False
    for vec in k7:
        s = [0, 0, 0, 0]
        for idx, bit in enumerate(vec):
            if bit:
                cm = col1_m2[sub[idx]]
                for j in range(4):
                    s[j] ^= cm[j]
        if any(s):
            ok1 = True
            break
    if not ok1:
        return False
    k1 = _ker_basis_mod2_from_4xk(tuple(col1[w] for w in sub), work_prec)
    for vec in k1:
        s = [0, 0, 0, 0]
        for idx, bit in enumerate(vec):
            if bit:
                cm = col7_m2[sub[idx]]
                for j in range(4):
                    s[j] ^= cm[j]
        if any(s):
            return True
    return False


def _gf2_poly_mul_int(a, b):
    res = 0
    cur = a
    x = b
    while x:
        if x & 1:
            res ^= cur
        cur <<= 1
        x >>= 1
    return res


def _gf2_poly_mod_int(a, m):
    dm = m.bit_length() - 1
    r = a
    while r.bit_length() - 1 >= dm:
        r ^= m << (r.bit_length() - 1 - dm)
    return r


def _build_f64_gauss_bundle():
    """Build exact F_64 = F_2[alpha]/(alpha^6+alpha+1), Z[zeta_63] canonical/twisted Gauss sums, A, R, C_3, C_21."""
    mod_f64 = (1 << 6) | (1 << 1) | 1
    check(fp_poly_is_irreducible((1, 1, 0, 0, 0, 0, 1), 2), "F_64 modulus X^6+X+1 irreducible mod 2")
    pows = [1]
    for _ in range(62):
        pows.append(_gf2_poly_mod_int(_gf2_poly_mul_int(pows[-1], 2), mod_f64))
    check(
        len(set(pows)) == 63 and _gf2_poly_mod_int(_gf2_poly_mul_int(pows[-1], 2), mod_f64) == 1,
        "F_64 generator primitive of order 63",
    )
    tr_tab = {}
    for x in range(64):
        s, cur = 0, x
        for _ in range(6):
            s ^= cur
            cur = _gf2_poly_mod_int(_gf2_poly_mul_int(cur, cur), mod_f64)
        tr_tab[x] = s
    check(all(v in (0, 1) for v in tr_tab.values()), "F_64 trace lands in F_2")
    phi63 = cyclotomic_poly_int(63)
    z_pows = [(1,) + (0,) * 35]
    for _ in range(62):
        sh = [0] + list(z_pows[-1])
        top = sh[36]
        if top:
            for ci in range(36):
                sh[ci] -= top * phi63[ci]
        z_pows.append(tuple(sh[:36]))

    def gauss_sum_z63(w, h_tw=0):
        acc = [0] * 36
        for k in range(63):
            sgn = -1 if tr_tab[pows[(k + h_tw) % 63]] else 1
            zp = z_pows[(w * k) % 63]
            for ci in range(36):
                if zp[ci]:
                    acc[ci] += sgn * zp[ci]
        return tuple(acc)

    u_primes = (
        (1, (1, 0, 0, 0, 0, 1, 1)),
        (19, (1, 0, 1, 1, 0, 1, 1)),
        (34, (1, 1, 0, 0, 1, 1, 1)),
        (43, (1, 1, 1, 0, 0, 1, 1)),
        (61, (1, 1, 0, 0, 0, 0, 1)),
        (22, (1, 1, 0, 1, 1, 0, 1)),
    )
    w_list = (1, 10, 13, 22, 31, 43)
    prod_h63 = (1,)
    for u_i, h_mp in u_primes:
        check(fp_poly_is_irreducible(h_mp, 2), f"F_64 factor h_{u_i} irreducible mod 2")
        prod_h63 = poly_mul_mod_m(prod_h63, h_mp, 2)
        rt = pows[(-u_i) % 63]
        acc, xp = 0, 1
        for coeff in h_mp:
            if coeff:
                acc ^= xp
            xp = _gf2_poly_mod_int(_gf2_poly_mul_int(xp, rt), mod_f64)
        check(acc == 0, f"F_64 Stickelberger root check u={u_i}")
    check(prod_h63 == poly_mod_m(phi63, 2), "F_64 prime factors product == Phi_63 mod 2")
    prec = 20
    mod20, mod19 = 1 << 20, 1 << 19
    lifts = tuple(hensel_lift_factor(phi63, h_mp, 2, prec)[0] for _, h_mp in u_primes)
    gs_w = {w: gauss_sum_z63(w, 0) for w in w_list + (3, 21)}

    def scalar_col(g_vec):
        out = []
        for h_l in lifts:
            _, rem = poly_divmod_monic_mod_m(g_vec, h_l, mod20)
            check(len(rem) == 1 and (rem[0] & 1) == 0, "F_64 Frobenius-fixed even sum")
            out.append((rem[0] >> 1) % mod19)
        return tuple(out)

    cols_a = tuple(scalar_col(gs_w[w]) for w in w_list)
    a_mat = tuple(tuple(cols_a[j][i] for j in range(6)) for i in range(6))
    r_mat = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
    cur = 1
    while cur < 19:
        cur = min(2 * cur, 19)
        cm = 1 << cur
        ar = [[sum(a_mat[i][t] * r_mat[t][j] for t in range(6)) % cm for j in range(6)] for i in range(6)]
        tm = [[((2 if i == j else 0) - ar[i][j]) % cm for j in range(6)] for i in range(6)]
        r_mat = [[sum(r_mat[i][t] * tm[t][j] for t in range(6)) % cm for j in range(6)] for i in range(6)]
    r_mat = tuple(tuple(row) for row in r_mat)
    c3 = scalar_col(gs_w[3])
    c21 = scalar_col(gs_w[21])
    p_vec = tuple(sum(r_mat[i][t] * c3[t] for t in range(6)) % mod19 for i in range(6))
    q_vec = tuple(sum(r_mat[i][t] * c21[t] for t in range(6)) % mod19 for i in range(6))
    return u_primes, w_list, z_pows, lifts, gs_w, a_mat, r_mat, c3, c21, p_vec, q_vec, gauss_sum_z63


def verify_section_4_spectrum_nonmatroid_and_f64():
    # --- Part A: F_16 complete spectrum D_16 = {2, 3, 4, 5} & same-pool non-matroidality ---
    # (The 28 F_16 Stickelberger leading-residue congruences are already verified once in Section 3.)
    ff16 = FiniteFieldFpf(2, (1, 1, 0, 0, 1))
    pf16 = ((1, (1, 0, 0, 1, 1)), (7, (1, 1, 0, 0, 1)))
    ring16 = CyclotomicRing(15, 2, pf16)
    phi15 = ring16.phi_ell

    # Galois Vandermonde unit-discriminant & exact generalized Cramer identity mod 2^24 across r = 1, 2, 3, 4 for u=1,7
    mod24 = 1 << 24

    def ok_mul(a, b, hl):
        _, r = poly_divmod_monic_mod_m(poly_mul_mod_m(a, b, mod24), hl, mod24)
        return r + (0,) * (4 - len(r))

    def ok_det(mat, hl):
        n = len(mat)
        if n == 1:
            return mat[0][0]
        acc = [0, 0, 0, 0]
        for col in range(n):
            sub = [row[:col] + row[col + 1 :] for row in mat[1:]]
            term = ok_mul(mat[0][col], ok_det(sub, hl), hl)
            for i in range(4):
                acc[i] = (acc[i] + term[i]) % mod24 if (col & 1) == 0 else (acc[i] - term[i]) % mod24
        return tuple(acc)

    cramer_cases = (
        (1, (1,), (2,)),                    # r = 1
        (1, (1, 2), (0, 3)),                # r = 2
        (7, (2, 7), (1, 2)),                # r = 2
        (1, (1, 2, 7), (0, 1, 3)),          # r = 3
        (3, (1, 3, 5), (0, 2, 3)),          # r = 3
        (3, (1, 2, 3, 5), (0, 1, 2, 3)),    # r = 4
    )
    for u_lbl, h_mp in pf16:
        h_l24, _ = hensel_lift_factor(phi15, h_mp, 2, 24)
        zp24 = [(1, 0, 0, 0)]
        for _ in range(14):
            _, rem = poly_divmod_monic_mod_m((0,) + zp24[-1], h_l24, mod24)
            zp24.append(rem + (0,) * (4 - len(rem)))
        v_mat = [[zp24[((1 << a) * b) % 15] for b in range(4)] for a in range(4)]
        det_v = ok_det(v_mat, h_l24)
        check(tuple(x & 1 for x in det_v) == (1, 0, 0, 0), f"det(V) unit at u={u_lbl}")
        for h_tw, w_sub, r_sub in cramer_cases:
            c_sub = [[zp24[(-h_tw * w) % 15][r] for w in w_sub] for r in r_sub]
            det_c = det_mod_pk(c_sub, 2, 24)
            v_rep = [list(row) for row in v_mat]
            for idx_r, r_col in enumerate(r_sub):
                e_col = (-h_tw * w_sub[idx_r]) % 15
                for a in range(4):
                    v_rep[a][r_col] = zp24[((1 << a) * e_col) % 15]
            det_vr = ok_det(v_rep, h_l24)
            lhs = tuple((det_c * det_v[i]) % mod24 for i in range(4))
            check(lhs == det_vr, f"exact generalized Cramer identity r={len(r_sub)} at u={u_lbl}, h={h_tw}")

    # Precompute 2^48 canonical local F_16 data & enumerate ALL 90 (6 baselines x 15 twists)
    prec = 48
    mod48 = 1 << prec
    h1_48, _ = hensel_lift_factor(phi15, pf16[0][1], 2, prec)
    h7_48, _ = hensel_lift_factor(phi15, pf16[1][1], 2, prec)

    def _zpows_48(hl):
        zp = [(1, 0, 0, 0)]
        for _ in range(14):
            _, rem = poly_divmod_monic_mod_m((0,) + zp[-1], hl, mod48)
            zp.append(rem + (0,) * (4 - len(rem)))
        return tuple(zp)

    z1, z7 = _zpows_48(h1_48), _zpows_48(h7_48)
    tr_sgn = tuple(1 if ff16.trace(ff16.pow_gen(k)) == 0 else -1 for k in range(15))
    g0_1, g0_7, val_1, val_7 = {}, {}, {}, {}
    for w in range(1, 15):
        c1, c7 = [0, 0, 0, 0], [0, 0, 0, 0]
        for k in range(15):
            s = tr_sgn[k]
            p_k = (w * k) % 15
            for j in range(4):
                c1[j] = (c1[j] + s * z1[p_k][j]) % mod48
                c7[j] = (c7[j] + s * z7[p_k][j]) % mod48
        check(c1[1] == c1[2] == c1[3] == 0 and c7[1] == c7[2] == c7[3] == 0, "F_16 canonical in Z_2")
        g0_1[w], g0_7[w] = c1[0], c7[0]
        val_1[w], val_7[w] = v2_int(c1[0]), v2_int(c7[0])

    # Same-pool non-matroidality witness S = {1,2,3,5,11,14} at h=3
    check(fp_poly_is_irreducible((1, 1, 1, 1, 1), 2), "Phi_5 irreducible mod 2")
    j5_h3 = (1, 2, 3, 5, 14)
    dets_h3 = local_twist_deletion_dets_mod_pk(ring16, j5_h3, 3, 10)
    check(all(d % 2 == 1 for d in dets_h3[1]) and all(d % 2 == 1 for d in dets_h3[7]), "all fifth-root 4x4 dets odd")
    gs5_h3 = tuple(ring16.gauss_sum(ff16, w, 3) for w in j5_h3)
    for coeffs, want_p in (((13, 13, 2, 14, 12), (1, 4)), ((12, 4, 2, 14, 13), (4, 1))):
        comb = ring16.zero_elem()
        for cw, el in zip(coeffs, gs5_h3):
            comb = ring16.add(comb, ring16.scale_int(cw, el))
        check(ring16.valuation_profile(comb) == want_p, f"J_5 exact integer witness {want_p}")

    # Exhaustive 90-case F_16 spectrum enumeration
    all_sizes = set()
    counts_11 = {}
    extreme_supports = 0
    for base in ((1, 1), (1, 2), (2, 1), (2, 2), (1, 3), (3, 1)):
        q1, q7 = base
        adm = tuple(w for w in range(1, 15) if val_1[w] >= q1 and val_7[w] >= q7)
        work_prec = prec - max(q1, q7)
        shift_mod = 1 << work_prec
        for h in range(15):
            col1, col7, col1_m2, col7_m2 = {}, {}, {}, {}
            for w in adm:
                check(
                    (g0_1[w] & ((1 << q1) - 1)) == 0 and (g0_7[w] & ((1 << q7) - 1)) == 0,
                    f"admissible F_16 canonical sum w={w} divisible by 2^q",
                )
                s1, s7 = g0_1[w] >> q1, g0_7[w] >> q7
                p_k = (-h * w) % 15
                c1 = tuple((s1 * z1[p_k][j]) % shift_mod for j in range(4))
                c7 = tuple((s7 * z7[p_k][j]) % shift_mod for j in range(4))
                col1[w], col7[w] = c1, c7
                col1_m2[w] = tuple(x & 1 for x in c1)
                col7_m2[w] = tuple(x & 1 for x in c7)
            min_masks = []
            by_sz = {sz: 0 for sz in range(2, 9)}
            w_bit = {w: 1 << i for i, w in enumerate(adm)}
            for sz in range(2, min(8, len(adm)) + 1):
                for sub in combinations(adm, sz):
                    m = 0
                    for w in sub:
                        m |= w_bit[w]
                    if any((m & mm) == mm for mm in min_masks):
                        continue
                    if _saturates_f16(sub, col1, col7, col1_m2, col7_m2, work_prec):
                        min_masks.append(m)
                        by_sz[sz] += 1
                        all_sizes.add(sz)
            if base == (1, 1):
                counts_11[h] = (by_sz[2], by_sz[3], by_sz[4], by_sz[5], by_sz[6] + by_sz[7] + by_sz[8])
            elif base in ((1, 3), (3, 1)):
                extreme_supports += sum(by_sz.values())
    check(sorted(all_sizes) == [2, 3, 4, 5] and extreme_supports == 0, "complete F_16 spectrum D_16 = {2,3,4,5}")
    # Verify exact extreme-orbit mod-2 rank table on O_1 = (1,2,4,8) and dual O_7 = (7,11,13,14) across all 15 twists
    exp_o1_ranks = {
        0: (1, 1),
        1: (3, 4), 2: (3, 4), 4: (3, 4), 8: (3, 4),
        3: (4, 4), 6: (4, 4), 9: (4, 4), 12: (4, 4),
        5: (2, 2), 10: (2, 2),
        7: (4, 3), 11: (4, 3), 13: (4, 3), 14: (4, 3),
    }
    for h in range(15):
        r1 = [sum(((z1[(-h * w) % 15][r] & 1) << j) for j, w in enumerate((1, 2, 4, 8))) for r in range(4)]
        r7 = [sum(((z7[(-h * w) % 15][r] & 1) << j) for j, w in enumerate((1, 2, 4, 8))) for r in range(4)]
        check((gf2_rank(r1), gf2_rank(r7)) == exp_o1_ranks[h], f"O_1 extreme-orbit mod-2 ranks at h={h}")
        d1 = [sum(((z1[(-h * w) % 15][r] & 1) << j) for j, w in enumerate((7, 11, 13, 14))) for r in range(4)]
        d7 = [sum(((z7[(-h * w) % 15][r] & 1) << j) for j, w in enumerate((7, 11, 13, 14))) for r in range(4)]
        check((gf2_rank(d1), gf2_rank(d7)) == (exp_o1_ranks[h][1], exp_o1_ranks[h][0]), f"O_7 dual ranks at h={h}")
    check(counts_11[0] == (16, 0, 0, 0, 0), "h=0 counts")
    for h in (1, 2, 4, 8):
        check(counts_11[h] == (0, 4, 44, 688, 0), f"h={h} counts")
    for h in (3, 6, 9, 12):
        check(counts_11[h] == (4, 0, 12, 100, 0), f"h={h} counts")
    for h in (5, 10):
        check(counts_11[h] == (8, 32, 8, 0, 0), f"h={h} counts")
    for h in (7, 11, 13, 14):
        check(counts_11[h] == (0, 4, 44, 728, 0), f"h={h} counts")

    # Certified Smith-lifting SNF (1,18)/(18,1) replay on all 5 minimal witnesses + low-precision false-positive separation
    for h_tw, weights in ((3, (1, 11)), (1, (1, 6, 11)), (1, (1, 2, 5, 11)), (3, (1, 2, 3, 5, 14)), (7, (1, 2, 4, 8, 7))):
        els = tuple(ring16.gauss_sum(ff16, w, h_tw) for w in weights)
        cnt_a, _ = count_lattice_realizations(ring16, els, (1, 18))
        cnt_b, _ = count_lattice_realizations(ring16, els, (18, 1))
        check(cnt_a > 0 and cnt_b > 0, f"SNF (1,18)/(18,1) on {weights}")
        for drop in range(len(weights)):
            sub_e = els[:drop] + els[drop + 1 :]
            del_a, _ = count_lattice_realizations(ring16, sub_e, (1, 18))
            del_b, _ = count_lattice_realizations(ring16, sub_e, (18, 1))
            check(del_a == 0 or del_b == 0, f"SNF deletion minimality on {weights}")
    # Genuine low-precision false positive: h=1, {1, 2, 13, 14}
    # Depth 4 is insufficient (passes); depth 5 already rejects it; depths 12 and 18 are certified sufficient.
    fp_els = tuple(ring16.gauss_sum(ff16, w, 1) for w in (1, 2, 13, 14))
    fp_4a, _ = count_lattice_realizations(ring16, fp_els, (1, 4))
    fp_4b, _ = count_lattice_realizations(ring16, fp_els, (4, 1))
    check(fp_4a == 4096 and fp_4b == 4096, "false positive passes (1,4)/(4,1)")
    for drop in range(4):
        sub_fp = fp_els[:drop] + fp_els[drop + 1 :]
        dfp_a, _ = count_lattice_realizations(ring16, sub_fp, (1, 4))
        dfp_b, _ = count_lattice_realizations(ring16, sub_fp, (4, 1))
        check(dfp_a == 0 or dfp_b == 0, "false positive also passes low-precision deletion check")
    for rej_depth in (5, 12, 18):
        ra, _ = count_lattice_realizations(ring16, fp_els, (1, rej_depth))
        rb, _ = count_lattice_realizations(ring16, fp_els, (rej_depth, 1))
        check(ra == 0 and rb == 0, f"depth {rej_depth} rejects false positive")
    for u_lbl, h_mp in pf16:
        h_l10, _ = hensel_lift_factor(phi15, h_mp, 2, 10)
        zp10 = [(1, 0, 0, 0)]
        for _ in range(14):
            _, rem = poly_divmod_monic_mod_m((0,) + zp10[-1], h_l10, 1024)
            zp10.append(rem + (0,) * (4 - len(rem)))
        c_fp = [[zp10[(-w) % 15][r] for w in (1, 2, 13, 14)] for r in range(4)]
        check(det_mod_pk(c_fp, 2, 10) == 1022, f"false positive det C^({u_lbl}) === -2 mod 1024")

    # --- Part B: Six-prime F_64 canonical W (d_min=6) & non-scalar 3-twist-class J_11 (d_min=11, exact gap=5) ---
    u_primes, w_list, _, lifts, gs_w, a_mat, r_mat, c3, c21, p_vec, q_vec, gauss_sum_z63 = _build_f64_gauss_bundle()
    mod19, mod16, mod15 = 1 << 19, 1 << 16, 1 << 15

    # Direct Stickelberger valuation + leading-residue check for ALL 62 x 6 = 372 (u, w) pairs over F_64
    n_stick_64 = 0
    for w_all in range(1, 63):
        gw_all = gs_w[w_all] if w_all in gs_w else gauss_sum_z63(w_all, 0)
        for p_idx, (u_i, _) in enumerate(u_primes):
            s2 = ((u_i * w_all) % 63).bit_count()
            m_s1 = 1 << (s2 + 1)
            _, rem_g = poly_divmod_monic_mod_m(gw_all, lifts[p_idx], m_s1)
            check(rem_g == (1 << s2,), f"F_64 Stickelberger val & leading residue u={u_i}, w={w_all}")
            gw_shifted = (gw_all[0] + ((-2) ** s2),) + gw_all[1:]
            _, rem_s = poly_divmod_monic_mod_m(gw_shifted, lifts[p_idx], m_s1)
            check(rem_s == (0,), f"F_64 v(G_w(1) + (-2)^s2) > s2 at u={u_i}, w={w_all}")
            n_stick_64 += 1
    check(n_stick_64 == 372, f"expected 372 F_64 Stickelberger leading-residue checks, got {n_stick_64}")

    # Exact global Z[zeta_63] identities
    for wb, wd in ((1, 2), (13, 26), (22, 44), (31, 62), (43, 23)):
        check(gauss_sum_z63(wd, 0) == gs_w[wb], f"F_64 g({wd}) == g({wb})")
    check(tuple(sum(gs_w[w][i] for w in w_list) for i in range(36)) == (6,) + (0,) * 35, "sum g(w) == 6")
    check(gs_w[21] == (8,) + (0,) * 35, "g(21) == 8")
    check(
        tuple(-2 * sum(gs_w[w][i] for w in (1, 22, 43)) - 4 * sum(gs_w[w][i] for w in (10, 13, 31)) for i in range(36))
        == tuple(3 * gs_w[3][i] for i in range(36)),
        "global Z[zeta_63] 3*g(3) identity",
    )
    exp_a512 = (
        (285, 70, 348, 412, 336, 88),
        (348, 285, 88, 70, 412, 336),
        (70, 412, 285, 336, 88, 348),
        (88, 348, 336, 285, 70, 412),
        (336, 88, 412, 348, 285, 70),
        (412, 336, 70, 88, 348, 285),
    )
    a512 = tuple(tuple(x % 512 for x in row) for row in a_mat)
    check(a512 == exp_a512 and det_mod_pk(a512, 2, 9) == 105, "F_64 common-baseline A mod 512 & det A === 105")
    inv_diag = pow(285, -1, 512)
    a512_piv = tuple(tuple((inv_diag * x) % 512 for x in row) for row in a512)
    check(det_mod_pk(a512_piv, 2, 9) == 81 and (105 * pow(285, -6, 512)) % 512 == 81, "F_64 pivot-normalized det === 81 mod 512")
    exp_r512 = (
        (229, 186, 452, 152, 488, 200),
        (452, 229, 200, 186, 152, 488),
        (186, 152, 229, 488, 200, 452),
        (200, 452, 488, 229, 186, 152),
        (488, 200, 152, 452, 229, 186),
        (152, 488, 186, 200, 452, 229),
    )
    check(tuple(tuple(x % 512 for x in row) for row in r_mat) == exp_r512, "F_64 R mod 512 exact")
    for i in range(6):
        for j in range(6):
            check((a_mat[i][j] & 1) == (1 if i == j else 0), "A mod 2 == I_6")
            check(sum(a_mat[i][t] * r_mat[t][j] for t in range(6)) % mod19 == (1 if i == j else 0), "A*R == I_6 mod 2^19")
    check(tuple((3 * x) % mod19 for x in p_vec) == (mod19 - 2, mod19 - 4, mod19 - 4, mod19 - 2, mod19 - 4, mod19 - 2), "3p exact")
    check(tuple((3 * x) % mod19 for x in q_vec) == (4, 4, 4, 4, 4, 4), "3q exact")

    # End-to-end 6-prime integral unit-axis realizations of J_11 mod 2^15
    j11 = (10, 22, 31, 43, 2, 26, 44, 62, 23, 3, 21)
    tw_cols = []
    for w in j11:
        g_tw = gauss_sum_z63(w, 21)
        p_polys = []
        for h_l in lifts:
            _, rem = poly_divmod_monic_mod_m(g_tw, h_l, mod16)
            check(all((c & 1) == 0 for c in rem), "J_11 twisted sum divisible by 2")
            p_polys.append(tuple(((rem[k] if k < len(rem) else 0) >> 1) % mod15 for k in range(6)))
        tw_cols.append(tuple(p_polys))
    z1_loc, z2_loc = [], []
    for h_l in lifts:
        _, r1 = poly_divmod_monic_mod_m((0,) * 42 + (1,), h_l, mod15)
        _, r2 = poly_divmod_monic_mod_m((0,) * 21 + (1,), h_l, mod15)
        z1_loc.append(r1 + (0,) * (6 - len(r1)))
        z2_loc.append(r2 + (0,) * (6 - len(r2)))
    exp_et = (1, 0, 0, 1, 3, 2)
    for t in range(6):
        e_t = min(v2_int(r_mat[1][t]), v2_int(r_mat[2][t]))
        check(e_t == exp_et[t], f"J_11 e_{t+1}")
        mask_et = (1 << e_t) - 1
        check((r_mat[1][t] & mask_et) == 0 and (r_mat[2][t] & mask_et) == 0, f"J_11 2^e_t | R_2t, R_3t at t={t}")
        xt, yt = r_mat[1][t] >> e_t, r_mat[2][t] >> e_t
        check((xt & 1) == 1 or (yt & 1) == 1, "J_11 unit in F_4")
        num_u = (xt * r_mat[0][t] - yt * r_mat[1][t]) % mod19
        num_v = (yt * r_mat[1][t]) % mod19
        check(num_u % 2 == 0, f"J_11 integral u numerator divisible by 2 at t={t}")
        check(num_v % 4 == 0, f"J_11 integral v correction divisible by 4 at t={t}")
        u_t = (3 * (num_u // 2)) % mod15
        v_t = (u_t + 3 * (num_v // 4)) % mod15
        coeffs = (
            tuple((xt * r_mat[i][t] - u_t * p_vec[i] - v_t * q_vec[i]) % mod15 for i in (1, 3, 4, 5))
            + tuple((yt * r_mat[j][t] - u_t * p_vec[j] - v_t * q_vec[j]) % mod15 for j in (0, 2, 3, 4, 5))
            + ((-u_t) % mod15, (-v_t) % mod15)
        )
        for p_idx in range(6):
            comb = [sum(coeffs[wi] * tw_cols[wi][p_idx][k] for wi in range(11)) % mod15 for k in range(6)]
            if p_idx != t:
                check(tuple(comb) == (0, 0, 0, 0, 0, 0), f"J_11 off-target zero at t={t}, p={p_idx}")
            else:
                want = tuple((xt * z1_loc[t][k] + yt * z2_loc[t][k]) % mod15 for k in range(6))
                check(tuple(comb) == want and any((c & 1) == 1 for c in comb), f"J_11 unit axis at t={t}")

    # All 11 single-element deletions of J_11: exact det M_del(1) mod 512 & all 66 nonzero mod 2^19
    orb_idx = {}
    for ci, wc in enumerate(w_list):
        cur = wc
        for _ in range(6):
            orb_idx[cur] = ci
            cur = (2 * cur) % 63
    base_mz, base_mz2 = (0, 2), (1,)
    exp_d1 = {10: 320, 22: 352, 31: 448, 43: 352, 2: 272, 26: 288, 44: 288, 62: 192, 23: 32, 3: 144, 21: 128}
    for w_del in j11:
        rem = tuple(u for u in j11 if u != w_del)
        pres_z = {orb_idx[u] for u in rem if (21 * u) % 63 == 21}
        pres_z2 = {orb_idx[u] for u in rem if (21 * u) % 63 == 42}
        mz = base_mz + tuple(sorted(i for i in range(6) if i not in pres_z and i not in base_mz))
        mz2 = base_mz2 + tuple(sorted(j for j in range(6) if j not in pres_z2 and j not in base_mz2))
        has3, has21 = (3 in rem), (21 in rem)
        for t in range(6):
            mat = []
            for i in mz:
                row = [r_mat[i][t], 0]
                if has3:
                    row.append((-p_vec[i]) % mod19)
                if has21:
                    row.append((-q_vec[i]) % mod19)
                mat.append(row)
            for j in mz2:
                row = [0, r_mat[j][t]]
                if has3:
                    row.append((-p_vec[j]) % mod19)
                if has21:
                    row.append((-q_vec[j]) % mod19)
                mat.append(row)
            check(det_mod_pk(mat, 2, 19) != 0, f"J_11 del w={w_del}, t={t} nonzero mod 2^19")
            if t == 0:
                check(det_mod_pk(mat, 2, 9) == exp_d1[w_del], f"J_11 del w={w_del} pinned det mod 512")
    # Exact same-pool gap(S) = 5 closure on S = W union J_11 (|S| = 13):
    # A 12-element subset S \ {w_0} can be minimal only if w_0 in W cap J_11 = {10, 22, 31, 43}.
    s_pool = tuple(sorted(set(w_list) | set(j11)))
    w_inter_j11 = tuple(w for w in w_list if w in j11)
    check(len(s_pool) == 13 and w_inter_j11 == (10, 22, 31, 43), "S = W union J_11 has |S|=13 and W cap J_11 = {10,22,31,43}")
    # Case w_0 = 10 (w_2): missing coord 2 in both z and z^2 blocks; at target t=1 (P_19, 1-indexed t=2),
    # R_{2,2} is odd while u*p_2 + v*q_2 = (4/3)(v-u) in 4*Z_2 forces both x and y even (non-saturating).
    check((r_mat[1][1] & 1) == 1 and p_vec[1] % 4 == 0 and q_vec[1] % 4 == 0, "S \\ {10} forces x,y even at t=2")
    for x8 in range(8):
        for y8 in range(8):
            for u8 in range(8):
                for v8 in range(8):
                    eq1 = (x8 * r_mat[1][1] - u8 * p_vec[1] - v8 * q_vec[1]) % 8
                    eq2 = (y8 * r_mat[1][1] - u8 * p_vec[1] - v8 * q_vec[1]) % 8
                    if eq1 == 0 and eq2 == 0:
                        check(((x8 | y8) & 1) == 0, "S \\ {10} mod-8 check at t=2")
    # Case w_0 = 22 (w_4): missing coord 4 in z-block and coord 2 in z^2-block; at target t=3 (1-indexed t=4),
    # R_{4,4} is odd with p_4,q_4 even (forcing x even) and v_2(R_{2,4})=1 with 4 | (p_2, q_2) (forcing y even).
    check(
        (r_mat[3][3] & 1) == 1 and p_vec[3] % 2 == 0 and q_vec[3] % 2 == 0
        and v2_int(r_mat[1][3]) == 1 and p_vec[1] % 4 == 0 and q_vec[1] % 4 == 0,
        "S \\ {22} forces x,y even at t=4",
    )
    for x8 in range(8):
        for y8 in range(8):
            for u8 in range(8):
                for v8 in range(8):
                    eq1 = (x8 * r_mat[3][3] - u8 * p_vec[3] - v8 * q_vec[3]) % 8
                    eq2 = (y8 * r_mat[1][3] - u8 * p_vec[1] - v8 * q_vec[1]) % 8
                    if eq1 == 0 and eq2 == 0:
                        check(((x8 | y8) & 1) == 0, "S \\ {22} mod-8 check at t=4")
    # Cases w_0 = 31 (w_5, idx 4) and w_0 = 43 (w_6, idx 5): S \ {w_0, 3} (size 11, using weight 21 alone) saturates!
    for drop_w, drop_i in ((31, 4), (43, 5)):
        sub11 = tuple(w for w in w_list if w != drop_w) + (2, 26, 44, 62, 23, 21)
        check(len(sub11) == 11 and set(sub11).issubset(set(s_pool) - {drop_w}), f"S \\ {{{drop_w}, 3}} proper 11-subset")
        sub_cols = []
        for w in sub11:
            g_tw = gauss_sum_z63(w, 21)
            p_polys = []
            for h_l in lifts:
                _, rem = poly_divmod_monic_mod_m(g_tw, h_l, mod16)
                check(all((c & 1) == 0 for c in rem), f"sub11 twisted sum w={w} divisible by 2")
                p_polys.append(tuple(((rem[k] if k < len(rem) else 0) >> 1) % mod15 for k in range(6)))
            sub_cols.append(tuple(p_polys))
        for t in range(6):
            ri_t, r2_t = r_mat[drop_i][t], r_mat[1][t]
            vi_t, v2_t = v2_int(ri_t), v2_int(r2_t)
            check(max(vi_t, v2_t) >= 2, f"max(v2(R_{drop_i+1},{t+1}), v2(R_2,{t+1})) >= 2")
            et = min(vi_t, v2_t)
            mask_et = (1 << et) - 1
            check((ri_t & mask_et) == 0 and (r2_t & mask_et) == 0, "2^et divides R_it, R_2t")
            xt = (r2_t >> et) % mod15
            yt = (ri_t >> et) % mod15
            check((xt & 1) == 1 or (yt & 1) == 1, f"S \\ {{{drop_w}, 3}} unit axis mod 2 at t={t}")
            prod_r = ri_t * r2_t
            shift_v = et + 2
            check((prod_r & ((1 << shift_v) - 1)) == 0, f"2^(et+2) | R_it * R_2t for drop {drop_w}, t={t}")
            vt = (3 * (prod_r >> shift_v)) % mod15
            z_idxs = tuple(i for i in range(6) if i != drop_i)
            z2_idxs = (0, 2, 3, 4, 5)
            coeffs = (
                tuple((xt * r_mat[i][t] - vt * q_vec[i]) % mod15 for i in z_idxs)
                + tuple((yt * r_mat[j][t] - vt * q_vec[j]) % mod15 for j in z2_idxs)
                + ((-vt) % mod15,)
            )
            for p_idx in range(6):
                comb = [sum(coeffs[wi] * sub_cols[wi][p_idx][k] for wi in range(11)) % mod15 for k in range(6)]
                if p_idx != t:
                    check(tuple(comb) == (0, 0, 0, 0, 0, 0), f"S \\ {{{drop_w}, 3}} off-target zero at t={t}, p={p_idx}")
                else:
                    want = tuple((xt * z1_loc[t][k] + yt * z2_loc[t][k]) % mod15 for k in range(6))
                    check(tuple(comb) == want and any((c & 1) == 1 for c in comb), f"S \\ {{{drop_w}, 3}} unit axis at t={t}")
    # Minimality of W (size 6), minimality of J_11 (size 11), and the 4-case exclusion of size-12 minimal subsets
    # together establish exact gap(W union J_11) = 11 - 6 = 5.
    gap_f64 = len(j11) - len(w_list)

    # Phi_9(X) = X^6 + X^3 + 1 three-triple obstruction control
    check(cyclotomic_poly_int(9) == (1, 0, 0, 1, 0, 0, 1), "Phi_9(X) = X^6 + X^3 + 1")
    for sub7 in combinations(range(9), 7):
        check(any({r, r + 3, r + 6}.issubset(sub7) for r in (0, 1, 2)), "any 7 ninth roots contain a dependent triple")

    return (
        f"D_16={sorted(all_sizes)} (90 cases + (1,18) SNF + false-pos depths 4,5,12,18) & F_64 ({n_stick_64} Stickelberger, J_11 6/6 axes, 66/66 dets, exact gap={gap_f64})",
        n_stick_64,
    )


# =============================================================================
# 7. Section 5: Uniform Infinite Family of Unbounded Same-Pool Non-Matroidality
# =============================================================================

def verify_section_5_infinite_nonmatroid_tower():
    # --- Part A: Tower invariants at f=6,12,18 & Stickelberger-exponent binary-weight audit at f=6,12 ---
    # Exact gaps g-1 (5, 143, 7775) follow analytically from Theorem 5; this loop verifies ell, h, g=phi(ell)/f,
    # orbit separation, 3*u_b === 3 (mod ell), and (at f=6,12) the binary-weight congruence wt_2(<u_i w_j>_ell)==1 iff i==j
    # (36 entries also verified on direct F_64 Gauss sums below; 20,736 entries at f=12 conditional on Stickelberger's theorem).
    tower = (
        (6, 63, 21, 6),
        (12, 4_095, 1_365, 144),
        (18, 262_143, 87_381, 7_776),
    )
    for f_val, exp_ell, exp_h, exp_g in tower:
        ell = (1 << f_val) - 1
        check(ell % 3 == 0, f"f={f_val} 3 | ell")
        h = ell // 3
        phi_ell = euler_phi_int(ell)
        check(ell == exp_ell and ell % 9 == 0 and h == exp_h and h % 3 == 0, f"f={f_val} divisibility")
        check(
            phi_ell * phi_ell > ell and ell > (1 << (f_val - 2)) and phi_ell > (1 << ((f_val // 2) - 1)),
            f"f={f_val} phi(ell) > sqrt(ell) > 2^(3r-1)",
        )
        check(phi_ell % f_val == 0 and phi_ell // f_val == exp_g, f"f={f_val} g = phi(ell)/f")
        ua, ub = 1, 1 + h
        check(gcd(ua, ell) == 1 and gcd(ub, ell) == 1 and ua % 3 == 1 and ub % 3 == 1, f"f={f_val} u_a, u_b")
        check((3 * ua) % ell == 3 and (3 * ub) % ell == 3, f"f={f_val} 3*u_a === 3*u_b === 3")
        orb_ua = frozenset((1 << j) % ell for j in range(f_val))
        check(ub not in orb_ua, f"f={f_val} u_b = 1+h distinct from 2-orbit of 1")
        if f_val in (6, 12):
            seen = set()
            w_reps = []
            for x in range(1, ell):
                if x in seen or gcd(x, ell) != 1:
                    continue
                orb = []
                cur = x
                for _ in range(f_val):
                    orb.append(cur)
                    seen.add(cur)
                    cur = (2 * cur) % ell
                check(len(set(orb)) == f_val, "full orbit size f")
                cand1 = [y for y in orb if y % 3 == 1]
                check(len(cand1) == f_val // 2, "half of orbit === 1 mod 3")
                w_reps.append(min(cand1))
            check(len(w_reps) == exp_g, f"f={f_val} enumerated all {exp_g} unit orbits")
            u_reps = tuple(pow(w, -1, ell) for w in w_reps)
            wt_hist = {}
            for i in range(exp_g):
                ui = u_reps[i]
                for j in range(exp_g):
                    wt = ((ui * w_reps[j]) % ell).bit_count()
                    if i == j:
                        check(wt == 1, "Stickelberger diagonal wt == 1")
                    else:
                        check(wt >= 2, "Stickelberger off-diagonal wt >= 2")
                    wt_hist[wt] = wt_hist.get(wt, 0) + 1
            exp_hist = (
                {1: 6, 2: 6, 3: 12, 4: 6, 5: 6}
                if f_val == 6
                else {1: 144, 2: 144, 3: 1152, 4: 2448, 5: 5040, 6: 2880, 7: 5040, 8: 2448, 9: 1152, 10: 144, 11: 144}
            )
            check(wt_hist == exp_hist, f"f={f_val} Stickelberger weight histogram")

    # --- Part B: Full F_64 Galois equivariance (252 exact Z[zeta_63] identities) & single-column witness J'_11 ---
    u_primes, w_list, z_pows, lifts, gs_w, a_mat, r_mat, c3, _, p_vec, _, gauss_sum_z63 = _build_f64_gauss_bundle()
    for i in range(6):
        for j in range(6):
            check((a_mat[i][j] & 1) == (1 if i == j else 0), "Stage 4 direct F_64 A mod 2 == I_6")
    mod20, mod19, mod16, mod15 = 1 << 20, 1 << 19, 1 << 16, 1 << 15
    u_vals = tuple(u_i for u_i, _ in u_primes)
    all_w = w_list + (3,)

    def galois_apply_z63(vec, k_auto):
        acc = [0] * 36
        for i, ci in enumerate(vec):
            if ci:
                zp = z_pows[(k_auto * i) % 63]
                for m in range(36):
                    if zp[m]:
                        acc[m] += ci * zp[m]
        return tuple(acc)

    # All 6 x 6 x 7 = 252 exact unreduced 36-coordinate Galois identities tau_k(g(u_i * w)) == g(k * u_i * w mod 63)
    gs_cache = {}
    for ui in u_vals:
        for w in all_w:
            mw = (ui * w) % 63
            if mw not in gs_cache:
                gs_cache[mw] = gauss_sum_z63(mw, 0)
    gal_count = 0
    for k_auto in u_vals:
        for ui in u_vals:
            for w in all_w:
                src = (ui * w) % 63
                dst = (k_auto * ui * w) % 63
                if dst not in gs_cache:
                    gs_cache[dst] = gauss_sum_z63(dst, 0)
                check(galois_apply_z63(gs_cache[src], k_auto) == gs_cache[dst], "exact Z[zeta_63] Galois identity")
                gal_count += 1
    check(gal_count == 252, "252 exact unreduced Z[zeta_63] Galois identities")

    # Direct modular equivariance: tau(A)=P_tau A, tau(C_3)=P_tau C_3, independent inversion tau(A)^{-1} == R P_tau^{-1}, tau(p)=p
    orb_to_idx = {}
    for idx, ui in enumerate(u_vals):
        cur = ui
        for _ in range(6):
            orb_to_idx[cur] = idx
            cur = (2 * cur) % 63
    for k_auto in u_vals:
        perm = tuple(orb_to_idx[(k_auto * ui) % 63] for ui in u_vals)
        tau_a = [[0] * 6 for _ in range(6)]
        for j, wj in enumerate(w_list):
            tau_gw = galois_apply_z63(gs_w[wj], k_auto)
            for i in range(6):
                _, rem = poly_divmod_monic_mod_m(tau_gw, lifts[i], mod20)
                check(len(rem) == 1 and (rem[0] & 1) == 0, "tau(G_w) scalar even mod 2^20")
                val_ij = (rem[0] >> 1) % mod19
                check(val_ij == a_mat[perm[i]][j], "tau(A) == P_tau A")
                tau_a[i][j] = val_ij
        tau_c3 = [0] * 6
        tau_g3 = galois_apply_z63(gs_w[3], k_auto)
        for i in range(6):
            _, rem = poly_divmod_monic_mod_m(tau_g3, lifts[i], mod20)
            check(len(rem) == 1 and (rem[0] & 1) == 0, "tau(G_3) scalar even mod 2^20")
            val_c = (rem[0] >> 1) % mod19
            check(val_c == c3[perm[i]], "tau(C_3) == P_tau C_3")
            tau_c3[i] = val_c
        # Independently invert tau(A) mod 2^19 via Newton lifting from P_tau^{-1} mod 2
        tau_r = [[1 if i == perm[j] else 0 for j in range(6)] for i in range(6)]
        cur_b = 1
        while cur_b < 19:
            cur_b = min(2 * cur_b, 19)
            cm = 1 << cur_b
            ar = [[sum(tau_a[i][t] * tau_r[t][j] for t in range(6)) % cm for j in range(6)] for i in range(6)]
            tm = [[((2 if i == j else 0) - ar[i][j]) % cm for j in range(6)] for i in range(6)]
            tau_r = [[sum(tau_r[i][t] * tm[t][j] for t in range(6)) % cm for j in range(6)] for i in range(6)]
        for i in range(6):
            for j in range(6):
                check(sum(tau_a[i][t] * tau_r[t][j] for t in range(6)) % mod19 == (1 if i == j else 0), "tau(A)*tau(R)==I_6")
                check(tau_r[i][j] == r_mat[i][perm[j]], "independent tau(A)^{-1} == R P_tau^{-1}")
            check(sum(tau_r[i][t] * tau_c3[t] for t in range(6)) % mod19 == p_vec[i], "independent tau(R)*tau(C_3) == p")

    # Nonvanishing of R and zero row proportionality with rows a=0, b=5
    a_idx, b_idx = 0, 5
    for i in range(6):
        for t in range(6):
            check(r_mat[i][t] % mod19 != 0, "R_{i,t} != 0")
    for t in range(6):
        for i in range(1, 6):
            check((p_vec[i] * r_mat[a_idx][t] - p_vec[a_idx] * r_mat[i][t]) % mod19 != 0, "no row proportionality with a")
        for j in range(5):
            check((p_vec[j] * r_mat[b_idx][t] - p_vec[b_idx] * r_mat[j][t]) % mod19 != 0, "no row proportionality with b")

    # Concrete F_64 single-correction-column witness J'_11: 6/6 integral unit-axis realizations mod 2^15
    jp11 = (10, 13, 22, 31, 43, 2, 20, 26, 44, 62, 3)
    tw_cols = []
    for w in jp11:
        g_tw = gauss_sum_z63(w, 21)
        p_polys = []
        for h_l in lifts:
            _, rem = poly_divmod_monic_mod_m(g_tw, h_l, mod16)
            check(all((c & 1) == 0 for c in rem), f"J'_11 twisted sum w={w} divisible by 2")
            p_polys.append(tuple(((rem[k] if k < len(rem) else 0) >> 1) % mod15 for k in range(6)))
        tw_cols.append(tuple(p_polys))
    z1_loc, z2_loc = [], []
    for h_l in lifts:
        _, r1 = poly_divmod_monic_mod_m((0,) * 42 + (1,), h_l, mod15)
        _, r2 = poly_divmod_monic_mod_m((0,) * 21 + (1,), h_l, mod15)
        z1_loc.append(r1 + (0,) * (6 - len(r1)))
        z2_loc.append(r2 + (0,) * (6 - len(r2)))

    check((p_vec[a_idx] & 1) == 0 and (p_vec[b_idx] & 1) == 0, "p_a, p_b divisible by 2")
    a_prime = (p_vec[a_idx] >> 1) % mod15
    b_prime = (p_vec[b_idx] >> 1) % mod15
    check((a_prime & 1) == 1 and (b_prime & 1) == 1, "a', b' odd units")
    for t in range(6):
        ra, rb = r_mat[a_idx][t], r_mat[b_idx][t]
        va, vb = v2_int(ra), v2_int(rb)
        e_t = min(va, vb)
        check(max(va, vb) >= 1, "max(r_a, r_b) >= 1")
        mask_et = (1 << e_t) - 1
        check((ra & mask_et) == 0 and (rb & mask_et) == 0, "2^e_t | R_{a,t}, R_{b,t}")
        xt = (a_prime * (rb >> e_t)) % mod15
        yt = (b_prime * (ra >> e_t)) % mod15
        prod_ab = ra * rb
        check((prod_ab & ((1 << (e_t + 1)) - 1)) == 0, "2^{e+1} | R_{a,t} R_{b,t}")
        ut = (prod_ab >> (e_t + 1)) % mod15
        coeffs = (
            tuple((xt * r_mat[i][t] - ut * p_vec[i]) % mod15 for i in (1, 2, 3, 4, 5))
            + tuple((yt * r_mat[j][t] - ut * p_vec[j]) % mod15 for j in (0, 1, 2, 3, 4))
            + ((-ut) % mod15,)
        )
        for p_idx in range(6):
            comb = [sum(coeffs[wi] * tw_cols[wi][p_idx][k] for wi in range(11)) % mod15 for k in range(6)]
            if p_idx != t:
                check(tuple(comb) == (0, 0, 0, 0, 0, 0), f"J'_11 off-target zero at t={t}, p={p_idx}")
            else:
                want = tuple((xt * z1_loc[t][k] + yt * z2_loc[t][k]) % mod15 for k in range(6))
                check(tuple(comb) == want and any((c & 1) == 1 for c in comb), f"J'_11 unit axis at t={t}")

    # All 66 (11 deletions x 6 targets) determinants mod 512 and mod 2^19 + exhaustive mod-512 check on (w=26, t=4)
    w_orb_idx = {}
    for ci, wc in enumerate(w_list):
        cur = wc
        for _ in range(6):
            w_orb_idx[cur] = ci
            cur = (2 * cur) % 63
    pinned_d512 = {10: 416, 13: 256, 22: 304, 31: 480, 43: 48, 2: 362, 20: 104, 26: 436, 44: 352, 62: 240, 3: 504}
    nz_512 = 0
    zero_512_pairs = []
    for w_del in jp11:
        rem = tuple(u for u in jp11 if u != w_del)
        pres_z = {w_orb_idx[u] for u in rem if (21 * u) % 63 == 21}
        pres_z2 = {w_orb_idx[u] for u in rem if (21 * u) % 63 == 42}
        mz = (0,) + tuple(sorted(i for i in range(6) if i not in pres_z and i != 0))
        mz2 = (5,) + tuple(sorted(j for j in range(6) if j not in pres_z2 and j != 5))
        has3 = 3 in rem
        for t in range(6):
            mat19 = []
            for i in mz:
                row = [r_mat[i][t], 0] + ([(-p_vec[i]) % mod19] if has3 else [])
                mat19.append(row)
            for j in mz2:
                row = [0, r_mat[j][t]] + ([(-p_vec[j]) % mod19] if has3 else [])
                mat19.append(row)
            d19 = det_mod_pk(mat19, 2, 19)
            d19_dir = det_small_direct_mod(mat19, mod19)
            check(d19 == d19_dir and d19 != 0, f"J'_11 del w={w_del}, t={t} nonzero mod 2^19")
            d512 = d19 % 512
            if t == 0:
                check(d512 == pinned_d512[w_del], f"J'_11 del w={w_del} t=0 pinned mod 512")
            if d512 != 0:
                nz_512 += 1
            else:
                zero_512_pairs.append((w_del, t, d19, [[c % 512 for c in r] for r in mat19]))
    check(nz_512 == 65 and len(zero_512_pairs) == 1, "65/66 nonzero mod 512")
    zw, zt, zd19, zm9 = zero_512_pairs[0]
    check((zw, zt, zd19) == (26, 4, 95_232), "unique mod-512-vanishing pair (w=26, t=4) has det === 95232 mod 2^19")

    # Exhaustively certify zero (x, y, u) mod 512 solutions with x or y odd for (w=26, t=4)
    a0, c0 = zm9[0][0], zm9[0][2]
    b1, c1 = zm9[1][1], zm9[1][2]
    b2, c2 = zm9[2][1], zm9[2][2]
    g0, g1 = gcd(a0, 512), gcd(b1, 512)
    m0_r, m1_r = 512 // g0, 512 // g1
    a0_inv = pow(a0 // g0, -1, m0_r) if m0_r > 1 else 0
    b1_inv = pow(b1 // g1, -1, m1_r) if m1_r > 1 else 0
    sol_cnt = 0
    for u in range(512):
        rhs0, rhs1 = (-c0 * u) % 512, (-c1 * u) % 512
        if rhs0 % g0 != 0 or rhs1 % g1 != 0:
            continue
        xb = ((rhs0 // g0) * a0_inv) % m0_r
        yb = ((rhs1 // g1) * b1_inv) % m1_r
        for k0 in range(g0):
            xv = xb + k0 * m0_r
            for k1 in range(g1):
                yv = yb + k1 * m1_r
                if (b2 * yv + c2 * u) % 512 == 0:
                    check(((xv | yv) & 1) == 0, "unexpected odd (x,y) mod 512 solution on (26,4)")
                    sol_cnt += 1
    check(sol_cnt == 1024, "exact 1024 even-(x,y) solutions mod 512 on (26,4)")

    return (
        f"f=6,12,18 tower invariants (g=6,144,7776) + 36 direct F_64 & 20736 f=12 wt_2 audit + {gal_count} Galois ids + J'_11 (6/6 axes, {nz_512}/66 mod 512, 66/66 mod 2^19)",
        0,
    )


def main():
    t0 = time.monotonic_ns()
    stages = (
        ("Section 2 (Theorem 1: Inertia Rigidity, O_E-CRT, F_27 +1 & F_25 p=5 Jumps)", verify_section_2_inertia_and_crt),
        ("Section 3 (Prop 2 & Theorems 2-3: Integral-Axis Saturation & F_16 Separations)", verify_section_3_integral_axis_and_separations),
        ("Section 4 (Theorem 4: Complete F_16 Spectrum, Non-Matroidality, & F_64 J_11)", verify_section_4_spectrum_nonmatroid_and_f64),
        ("Section 5 (Theorem 5: Uniform Infinite Non-Matroidal Tower f=6r & J'_11)", verify_section_5_infinite_nonmatroid_tower),
    )
    print("=" * 96)
    print("EXACT INTEGER VERIFICATION: Cyclotomic Gauss-Sum p-Adic Valuation Lattices")
    print("=" * 96)
    total_stick = 0
    for title, fn in stages:
        ts = time.monotonic_ns()
        summary, n_stick = fn()
        total_stick += n_stick
        dt_ms = (time.monotonic_ns() - ts) // 1_000_000
        print(f"  [PASS] {title} ({dt_ms} ms)")
        print(f"         -> {summary}")
    check(total_stick == 602, f"expected 602 total Stickelberger leading-residue congruences, got {total_stick}")
    total_ms = (time.monotonic_ns() - t0) // 1_000_000
    print("=" * 96)
    print(f"ALL {len(stages)}/{len(stages)} VERIFICATION STAGES PASSED (exact integer arithmetic, {total_stick} Stickelberger congruences) in {total_ms} ms.")
    print("Scope: Pure algebraic number theory / p-adic lattice results; ordinary BPP vs BQP remains OPEN.")
    print("=" * 96)


if __name__ == "__main__":
    main()
