#!/usr/bin/env python3
"""Finite calculations for Donkin's tilting module conjecture in type A.

Requires Python >= 3.8 and only the standard library.

Weights outside PBW calculations are tuples of Dynkin coefficients.
All matrices are over F_p. No prior decomposition tables or network inputs.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, prod

if not __debug__:
    raise SystemExit("Run with assertions enabled")


def digits(s):
    return tuple(map(int, s))


def name(t):
    return "".join(map(str, t))


def parts(a):
    return tuple(sum(a[i:]) for i in range(len(a) + 1))


def dyn(v):
    return tuple(a - b for a, b in zip(v, v[1:]))  # noqa: RUF007 (Python 3.8)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(x, c):
    return tuple(i * c for i in x)


def shift(v, i, j, r):
    t = list(v)
    t[i] += r
    t[j] -= r
    return tuple(t)


def aligned(y, top):
    """Lift y to the total of the GL weight top. Return None off its root coset."""
    u = parts(y)
    c, b = divmod(sum(top) - sum(u), len(top))
    if b:
        return None
    return tuple(t + c for t in u)


def differences(x, y):
    v = parts(x)
    w = aligned(y, v)
    if w is None:
        return None
    return tuple(sum(v[:i]) - sum(w[:i]) for i in range(1, len(v)))


def below(x, y):
    c = differences(x, y)
    return c is not None and min(c) >= 0


def residue(y, p):
    u = parts(y)
    return tuple(sorted((len(u) * t - sum(u)) % (len(u) * p) for t in u))


def linked_below(x, p):
    """All dominant y <= x in the same unshifted affine orbit.

    Use equal-degree partitions. Remaining entries cannot exceed the
    previous one and their sum is fixed. The suffix bound is dominance.
    """
    v = parts(x)
    n = len(v)

    def rec(hi, total, rem, start):
        j = len(start)
        if j == n:
            if total == 0:
                y = dyn(start)
                assert residue(y, p) == residue(x, p) and below(x, y)
                yield y
            return
        lo = (total + n - j - 1) // (n - j)
        hi = min(hi, total - sum(v[j + 1 :]))
        for r in sorted(set(rem)):
            rest = list(rem)
            rest.remove(r)
            for t in range(hi - (hi - r) % p, lo - 1, -p):
                yield from rec(t, total - t, rest, start + (t,))

    result = sorted(rec(v[0], sum(v), [t % p for t in v], ()))
    assert len(set(result)) == len(result) and x in result
    return result


def orbit(a):
    return set(permutations(parts(a)))


def weyl_dim(a):
    v = parts(add(a, (1,) * len(a)))
    pairs = list(combinations(range(len(v)), 2))
    d, r = divmod(prod(v[i] - v[j] for i, j in pairs), prod(j - i for i, j in pairs))
    assert not r
    return d


def upward(x, y, p):
    return [
        i
        for i in range(len(x))
        if below(x, dyn(sorted(shift(parts(y), i, i + 1, p), reverse=True)))
    ]


def root_tests(n, p):
    rho = (1,) * (n - 1)
    S = scale(rho, p - 1)
    roots = [shift((0,) * n, i, j, 1) for i, j in combinations(range(n), 2)]
    assert len(roots) == n * (n - 1) // 2
    assert dyn(tuple(map(sum, zip(*roots)))) == scale(rho, 2)
    assert weyl_dim(S) == p ** len(roots)
    assert len(set(residue(rho, p))) == min(p, n)
    for x in product(range(p), repeat=n - 1):
        lam = add(S, scale(x[::-1], -1))
        assert add(scale(S, 2), scale(lam[::-1], -1)) == add(S, x)
        if n == p == 5:
            assert (residue(x, p) == residue(S, p)) == (len(set(residue(x, p))) == n)
            assert (residue(x, p) == residue(S, p)) == (
                residue(add(lam, rho), p) == residue(rho, p)
            )
        # Fundamental alcove test for lam + rho, and all affine walls.
        v = parts(add(lam, rho))
        assert (max(v) - min(v) <= p) == (sum(lam) + n - 1 <= p)
        assert (len(set(residue(x, p))) == n) == (len({t % p for t in v}) == n)


# PBW exponents in lexicographic (column,row) order for lower triangular
# matrices. v denotes S + (weight - highest weight) in GL coordinates.
@lru_cache(None)
def bounded(n, s, p):
    if not n:
        return [()] if s == 0 else []
    if not 0 <= s <= n * (p - 1):
        return []
    return [(i,) + t for i in range(p) for t in bounded(n - 1, s - i, p)]


@lru_cache(None)
def mons(p, v):
    if not v:
        return [()]
    n = len(v)
    if min(v) < 0 or max(v) > (n - 1) * (p - 1):
        return []
    out = []
    for a in bounded(n - 1, (n - 1) * (p - 1) - v[0], p):
        w = tuple(t - s for t, s in zip(v[1:], a))
        out.extend(a + b for b in mons(p, w))
    return out


def kernel_check_3(Z, K):
    """Independent rank check via projection, no bordered matrix.

    Represent a ternary vector by disjoint masks of 1 and -1. Pivot
    from the left and reduce the two arguments of Z modulo rows of K.
    """
    d = len(Z)

    def convert(rows):
        out = []
        for row in rows:
            data = row.to_bytes(d, "little")
            assert max(data, default=0) < 3
            out.append(
                tuple(sum(1 << i for i, c in enumerate(data) if c == t) for t in (1, 2))
            )
        return out

    def reduce_row(row, pivots):
        a, b = row
        for bit, (c, e) in pivots.items():
            if a & bit:
                c, e = e, c
            elif not (b & bit):
                continue
            # Add the two ternary vectors using 1+1=-1, -1-1=1.
            a, b = (
                (a & ~(c | e)) | (c & ~(a | b)) | (b & e),
                (b & ~(c | e)) | (e & ~(a | b)) | (a & c),
            )
        return a, b

    def echelon(rows):
        pivots = {}
        for row in rows:
            a, b = reduce_row(row, pivots)
            if a | b:
                bit = (a | b) & -(a | b)
                pivots[bit] = (a, b) if a & bit else (b, a)
        return pivots

    U = convert(Z)
    L = echelon(convert(K))
    right = [reduce_row(row, L) for row in U]
    assert all(not ((a | b) & sum(L)) for a, b in right)
    both = []
    for j in range(d):
        col = tuple(
            sum(1 << i for i, row in enumerate(right) if row[t] & (1 << j))
            for t in range(2)
        )
        both.append(reduce_row(col, L))
    return len(L), len(echelon(U)), len(echelon(right)), len(echelon(both))


def partition_check(x, p, labels):
    """Independent enumeration without pruning by residues during recursion."""
    v = parts(x)
    target = residue(x, p)

    def visit(left, cap, length, prefix):
        if not length:
            if not left:
                y = dyn(prefix)
                if below(x, y) and residue(y, p) == target:
                    yield y
            return
        for i in range((left + length - 1) // length, min(cap, left) + 1):
            yield from visit(left - i, i, length - 1, prefix + (i,))

    assert set(visit(sum(v), v[0], len(v), ())) == set(labels)


class Module:
    """Distribution basis of the baby Weyl module and its simple quotient."""

    def __init__(self, x, p):
        self.n = n = len(x) + 1
        self.top = parts(x)
        self.x = x
        self.p = p
        self.R = list(combinations(range(n), 2))
        self.m = len(self.R)
        self.C = {a: i for i, a in enumerate(self.R)}
        self.S = tuple((p - 1) * (n - 1 - j) for j in range(n))
        self.tables = [bytes((i * j) % p for j in range(256)) for i in range(p)]
        self.inv = [0] + [pow(i, p - 2, p) for i in range(1, p)]
        self.maps = {}
        self.derivatives = {}
        self.width = 0

    def wt(self, a):
        u = aligned(a, self.top)
        assert u is not None
        return tuple(t + b - c for t, b, c in zip(u, self.S, self.top))

    def release(self):
        self.maps.clear()
        mons.cache_clear()

    def identity(self, v):
        self.width = len(self.basis(v))
        return [1 << (i if self.p == 2 else 8 * i) for i in range(self.width)]

    def basis(self, v):
        return mons(self.p, v)

    def indices(self, v):
        return {t: i for i, t in enumerate(self.basis(v))}

    def deriv(self, i, j):
        """Displacements and linear coefficients for the action on dual polynomials."""
        if (i, j) in self.derivatives:
            return self.derivatives[i, j]
        p = self.p
        C = self.C
        m = self.m
        D = defaultdict(lambda: [0] * (m + 1))

        def key(*pairs):
            s = [0] * m
            for a, b in pairs:
                if a != b:
                    s[C[b, a]] += 1
            return s

        def term(c, k, *pairs):
            s = key(*pairs)
            if k >= 0:
                s[k] -= 1
            D[tuple(s)][k] += c

        if i > j:
            for b in range(j + 1):
                term(-1, C[b, i], (j, b))
        else:
            # A_{ab}= -L^{-1}_{ai} L_{jb},  a>=i; b<=j
            for k in range(i, self.n):
                for t in range(1 << max(0, k - i - 1)):
                    seq = (
                        [i]
                        + [h for h in range(i + 1, k) if t >> (h - i - 1) & 1]
                        + ([k] if k > i else [])
                    )
                    path = list(zip(seq[1:], seq))
                    c = (-1) ** len(path)
                    if k <= j:
                        term(-c * self.top[k], -1, *path, (j, k))
                    for b in range(min(j + 1, k)):
                        for a in range(k, self.n):
                            term(-c, C[b, a], *path, (j, b), (a, k))
        self.derivatives[i, j] = [
            (d, [(i, x % p) for i, x in enumerate(r[:-1]) if x % p], r[-1] % p)
            for d, r in D.items()
            if any(x % p for x in r)
        ]
        return self.derivatives[i, j]

    def links(self, v, i, j):
        """Negative transpose of the infinitesimal action."""
        if (v, i, j) in self.maps:
            return self.maps[v, i, j]
        to = self.indices(v)
        p = self.p
        dest = shift(v, i, j, 1)
        L = []
        if to:
            dd = self.deriv(i, j)
            for a, m in enumerate(self.basis(dest)):
                for d, R, k in dd:
                    c = (sum(m[t] * u for t, u in R) + k) % p
                    if not c:
                        continue
                    b = to.get(add(m, d))
                    if b != None:
                        L.append((b, a, p - c))
        self.maps[v, i, j] = L
        return L

    def dp(self, v, i, r):
        """Coefficient of t^r for x_{i,i+1}(t), via inverse transpose."""
        dest = shift(v, i, i + 1, r)
        to = self.indices(v)
        p = self.p
        C = self.C
        if not to:
            return []
        z = C[i, i + 1]
        pairs = [(C[h, i], C[h, i + 1], -1, 0) for h in range(i)]
        pairs += [(C[i + 1, h], C[i, h], 1, 1) for h in range(i + 2, self.n)]
        L = []
        for a, m in enumerate(self.basis(dest)):
            base = (
                self.top[i]
                - self.top[i + 1]
                - sum(m[C[i, h]] for h in range(i + 1, self.n))
            )
            terms = [(list(m), base, 0, 1)]
            for h, k, sgn, s in pairs:
                tmp = []
                for w, u, t, c in terms:
                    for q in range(min(r - t, w[h], p - 1 - w[k]) + 1):
                        x = w.copy()
                        x[h] -= q
                        x[k] += q
                        tmp.append((x, u + s * x[h], t + q, c * comb(w[h], q) * sgn**q))
                terms = tmp
            for w, u, t, c in terms:
                q = r - t
                if q + w[z] >= p:
                    continue
                w[z] += q
                c = (c * comb(u % p, q) * (-1) ** q) % p
                if c:
                    L.append((to[tuple(w)], a, ((-1) ** r * c) % p))
        return L

    def act(self, X, r, L, c=1):
        """Left action on many vectors. Reduce before a byte could overflow."""
        out = [0] * r
        p = self.p
        if p == 2:
            assert c % 2
            for a, b, q in L:
                if q % 2:
                    out[b] ^= X[a]
        else:
            counts = [0] * r
            limit = 1 + (255 - (p - 1)) // ((p - 1) ** 2)
            for a, b, q in L:
                counts[b] += 1
                if counts[b] >= limit:
                    out[b] = self.reduce([out[b]])[0]
                    counts[b] = 1
                out[b] += ((q * c) % p) * X[a]
            out = self.reduce(out)
        return out

    def reduce(self, X):
        if self.p == 2:
            return X
        t = self.tables[1]
        w = self.width
        return [
            int.from_bytes(x.to_bytes(w, "little").translate(t), "little") if x else 0
            for x in X
        ]

    def op(self, X, v, i, j, c):
        L = self.links(v, i, j)
        w = shift(v, i, j, 1)
        return self.act(X, len(self.basis(w)), L, c)

    def D(self, X, v, i, j):
        p = self.p
        if not self.basis(shift(v, i, j, 1)):
            return X
        # Z after step k is E_ij^(k) on the original input.
        Z = X
        for k in range(1, p):
            w = shift(v, i, j, k - 1)
            if not self.basis(shift(v, i, j, k)):
                break
            Z = self.op(Z, w, i, j, self.inv[k])
            Y = Z
            for h in range(k, 0, -1):
                Y = self.op(
                    Y,
                    shift(v, i, j, h),
                    j,
                    i,
                    self.inv[h] * (-1 if h == k and k % 2 else 1),
                )
            if p == 2:
                X = [a ^ b for a, b in zip(X, Y)]
            else:
                X = self.reduce([a + b for a, b in zip(X, Y)])
        return X

    def elim(self, X, base=None):
        """Exact row elimination, bit rows for 2 and byte rows for 3 and 5."""
        p = self.p
        if base is None:
            base = {}
        if p == 2:
            for a in X:
                while a:
                    d = a.bit_length() - 1
                    if d not in base:
                        base[d] = a
                        break
                    a ^= base[d]
            return base
        tab = self.tables
        rd = tab[1]
        for a in X:
            while a:
                d = (a.bit_length() - 1) // 8
                k = a >> (8 * d)
                assert 1 <= k < p
                if d not in base:
                    t = a.to_bytes(d + 1, "little")
                    base[d] = [0] + [
                        int.from_bytes(
                            t.translate(tab[(-j * self.inv[k]) % p]), "little"
                        )
                        for j in range(1, p)
                    ]
                    break
                a = int.from_bytes(
                    (a + base[d][k]).to_bytes(d + 1, "little").translate(rd), "little"
                )
        return base

    def rank(self, X):
        return len(self.elim(X))

    def form(self, v, Y):
        """Apply the contravariant Gram matrix to columns Y at v.
        Traverse PBW monomials by common prefixes. Evaluate the transposed
        word against the highest coefficient, dividing at every step.
        """
        basis = self.basis(v)
        assert len(Y) == len(basis)
        if not basis:
            return []
        A = [None] * len(Y)

        def visit(k, ids, w, Z):
            if k == self.m:
                assert len(ids) == len(Z) == 1 and w == self.S
                A[ids[0]] = Z[0]
                return
            i, j = self.R[k]
            groups = [[] for _ in range(self.p)]
            for s in ids:
                groups[basis[s][k]].append(s)
            for h in range(1 + max(h for h, g in enumerate(groups) if g)):
                if h:
                    Z = self.op(Z, w, i, j, self.inv[h])
                    w = shift(w, i, j, 1)
                if groups[h]:
                    visit(k + 1, groups[h], w, Z)

        visit(0, list(range(len(Y))), v, Y)
        assert None not in A
        return A

    def simple_dim(self, y):
        v = self.wt(y)
        return self.rank(self.form(v, self.identity(v)))

    def upper(self, v, X):
        """Stack A_(y+r alpha_i) E_i^(r), r a positive power of p."""
        K = []
        for i in range(self.n - 1):
            r = self.p
            while r < self.n * self.p:
                w = shift(v, i, i + 1, r)
                if self.basis(w):
                    K += self.form(w, self.act(X, len(self.basis(w)), self.dp(v, i, r)))
                r *= self.p
        return K

    def transfer(self, v, X, reverse=False):
        Z = X
        for i, j in reversed(self.R) if reverse else self.R:
            Z = self.D(Z, v, i, j)
        return self.form(v, Z)

    def lower_rank(self, v, Z):
        """Stack transposed positive divided powers on the dual realization."""
        N = []
        for i in range(self.n - 1):
            r = self.p
            while r < self.n * self.p:
                w = shift(v, i + 1, i, r)
                if self.basis(w):
                    L = [(b, a, c) for a, b, c in self.dp(w, i, r)]
                    N += self.act(Z, len(self.basis(w)), L)
                r *= self.p
        return self.rank(N)

    def restricted_form(self, Z, K):
        """Rank of Z on ker K by a bordered matrix. Only used at p=3."""
        assert self.p == 3
        d = len(Z)
        border = [
            row + sum(((t >> (8 * i)) & 255) << (8 * (d + j)) for j, t in enumerate(K))
            for i, row in enumerate(Z)
        ]
        return self.rank(border + K) - 2 * self.rank(K)

    def experiment(self, y, gram=False, check=False):
        v = self.wt(y)
        X = self.identity(v)
        p = self.p
        K = self.upper(v, X)
        Z = self.transfer(v, X)
        r = self.rank(Z)
        k = self.rank(K)
        h = self.rank(K + Z) - k
        assert 0 <= h <= r
        if check:
            A = self.form(v, X)
            assert self.rank(A) == self.rank(A + K + Z)
            assert Z == self.transfer(v, X, True)
            for mat in (A, Z):
                data = [row.to_bytes(len(X), "little") for row in mat]
                assert all(
                    data[i][j] == data[j][i] for i in range(len(X)) for j in range(i)
                )
            for i in range(self.n - 1):
                assert sorted(self.links(v, i, i + 1)) == sorted(self.dp(v, i, 1))
                for t in range(1, p):
                    w = shift(v, i, i + 1, t)
                    Y = X
                    for q in range(1, t + 1):
                        Y = self.op(Y, shift(v, i, i + 1, q - 1), i, i + 1, self.inv[q])
                    assert self.act(X, len(self.basis(w)), self.dp(v, i, t)) == Y
        g = self.restricted_form(Z, K) if gram else None
        if check:
            assert p == 3
            assert kernel_check_3(Z, K) == (k, r, h, g)
        # Invariant upper bound is needed only if the map misses some
        # vectors of M_nu. At the opposite weight take U^- invariants.
        if r != h or check:
            vlow = self.wt(tuple(t % p - p * (u // p) for t, u in zip(y, y[::-1])))
            Zlow = Z if vlow == v else self.transfer(vlow, self.identity(vlow))
            assert self.rank(Zlow) == r
            f = self.lower_rank(vlow, Zlow)
        else:
            f = 0
        self.release()
        return len(X), k, r, h, g, f


def block_check(M, layers):
    """Compare character and Hom(Delta,-) for the complete affine block."""
    p, n = M.p, M.n
    rho_lift = tuple(range(n - 1, -1, -1))
    mult = {y: M.simple_dim(y) for y in layers}
    coeff = Counter()
    weights = {}
    for y in layers:
        for w in orbit(y):
            u = add(w, scale(rho_lift, p))
            if len(set(u)) < n:
                continue
            sign = (-1) ** sum(u[i] < u[j] for i, j in M.R)
            z = tuple(a - p for a in dyn(sorted(u, reverse=True)))
            coeff[z] += sign * mult[y]
            if min(dyn(w)) > -p:
                weights[dyn(w)] = mult[y]
    assert set(coeff) == set(weights)
    assert M.x == M.x[::-1]
    assert (
        len(coeff) == 187 and sum(coeff.values()) == 9112 and min(coeff.values()) == 1
    )
    S = (p - 1,) * (n - 1)
    total = sum(h * weyl_dim(add(S, z)) for z, h in coeff.items())
    assert total == 973429850880
    assert total == p**M.m * sum(len(orbit(y)) * mult[y] for y in layers)
    checked = 0
    for z, d in sorted(weights.items()):
        assert weights[z[::-1]] == d and coeff[z[::-1]] == coeff[z]
        if z > z[::-1]:
            continue  # diagram automorphism
        v = M.wt(z)
        K = M.upper(v, M.identity(v))
        assert d - M.rank(K) == coeff[z], z
        checked += 1
        M.release()
    assert checked == 113
    print(
        "SL6 block:",
        len(coeff),
        "weights,",
        checked,
        "up to reversal,",
        sum(coeff.values()),
        "sections, dimension",
        total,
        flush=True,
    )
    return mult


def plus_orbits(u, v, p):
    """Product s(u) s(pv), retaining the coefficient of each dominant weight."""
    out = Counter()
    A = orbit(u)
    for b in orbit(v):
        b = scale(b, p)
        for a in A:
            t = dyn(add(a, b))
            if min(t) >= 0:
                out[t] += 1
    return out


def witness():
    p, n = 3, 6
    S = (2,) * 5
    a, b, c, x = map(digits, ("00200", "10201", "01210", "21212"))
    lam = add(S, scale(x[::-1], -1))
    mu = add(S, scale(a[::-1], -1))
    assert (name(lam), name(mu), name(add(S, x))) == ("01010", "22022", "43434")
    assert residue(a, p) == residue(x, p)
    assert name(add(S, a)) == "22422"
    theta = (1, 0, 0, 0, 1)
    assert weyl_dim(theta) == n * n - 1 == 35
    assert len(orbit(theta)) == n * (n - 1)
    assert add(a, scale(theta, p)) == digits("30203")
    assert min(differences(x, a)) > 0
    # Entries are checked outputs, in order weight multiplicity, first
    # kernel multiplicity, rank on rational highest vectors.
    expected = {
        "00200": (424, 62, 54),
        "00400": (31, 31, 31),
        "01032": (8, 6, 6),
        "01210": (80, 33, 33),
        "10023": (25, 13, 13),
        "10201": (190, 31, 31),
        "21212": (1, 1, 1),
        "23010": (8, 6, 6),
        "30203": (3, 1, 1),
        "32001": (25, 13, 13),
    }
    M = Module(x, p)
    layers = linked_below(x, p)
    partition_check(x, p, layers)
    assert set(map(name, layers)) == set(expected)
    # Use the highest-weight contravariant form for both multiplicities.
    R = {}
    G = {}
    for y in layers:
        d, k, r, h, g, f = M.experiment(y, gram=True, check=(y == a))
        R[y] = r
        G[y] = g
        assert (r, g) == expected[name(y)][1:]
        if y == a:
            assert (d, k, r, h, g, f) == (1282, 99, 62, 56, 54, 5)
            rational, extendible = r - f, h
            print(
                "SL6 witness: PBW",
                d,
                "raising rank",
                k,
                "socle",
                r,
                "rational",
                r - f,
                "extendible",
                h,
                "tilting",
                g,
                flush=True,
            )
    assert [(name(y), R[y]) for y in layers if tuple(i % p for i in y) == a] == [
        ("00200", 62),
        ("30203", 1),
    ]
    mult = block_check(M, layers)
    assert all(mult[y] == expected[name(y)][0] for y in layers)
    print("y     L(x)_y  G1T  G")
    for y in layers:
        print(f"{name(y)} {mult[y]:6d} {R[y]:4d} {G[y]:3d}")
    # Q and T Steinberg quotients are encoded in distinct finite orbits.
    Q = {}
    for u in (a, b, c, x):
        V = Module(u, p)
        dom = linked_below(u, p)
        partition_check(u, p, dom)
        if u == x:
            q = Counter(mult)
        else:
            q = Counter({y: V.simple_dim(y) for y in dom})
            assert all(max(y) < p for y in dom)
            assert set(dom) == {a: {a}, b: {a, b}, c: {a, b, c}}[u]
        for y in dom:
            if y == u:
                continue
            a0 = tuple(t % p for t in y)
            v = tuple(t // p for t in y)
            if a0 not in Q:
                assert linked_below(a0, p) == [a0]
                Q[a0] = Counter({a0: 1})
            if u == x:
                r = R[y]
                if sum(v) == 1:
                    assert a0 != a and linked_below(a0, p) == [a0]
                    assert not below(a0, a)
                elif sum(v):
                    assert y == digits("30203") and a0 == a and G[y] == 1
                else:
                    assert y in (a, b, c)
            else:
                _, _, r, h, g, _ = V.experiment(y, gram=True)
                assert r == h == g
                assert (V.simple_dim(y), r) == {
                    (b, a): (9, 6),
                    (c, a): (9, 3),
                    (c, b): (3, 1),
                }[u, y]
                if y == a:
                    assert not upward(u, y, p)
            for t, e in Q[a0].items():
                for j, h in plus_orbits(t, v, p).items():
                    q[j] -= r * e * h
        assert min(q.values()) >= 0 and q[u] == 1
        Q[u] = +q
    assert Q[a] == {a: 1} and Q[b] == {a: 3, b: 1} and Q[c] == {a: 3, b: 2, c: 1}
    assert [Q[x][y] for y in layers] == [25, 0, 2, 4, 5, 11, 1, 2, 2, 5]
    # The only higher twist in the root coset of zero is the adjoint.
    # T(theta)=End(k^6), hence contributes 6 copies at weight zero.
    excess = R[a] - G[a] - n * G[digits("30203")]
    assert excess == 2
    # The other summands contribute 54 identities and the invariant
    # scalar line of End(k^6). All these maps extend.
    other = G[a] + G[digits("30203")]
    assert (rational - other, extendible - other) == (excess, 1)
    assert rational - extendible == 1
    print(
        "SL6 socle maps into T(43434):",
        excess,
        "extendible:",
        extendible - other,
        "Ext^1 for Delta(22422)/L(22022):",
        rational - extendible,
        flush=True,
    )
    assert all(R[y] == G[y] for y in layers if y != a)
    t = Q[x].copy()
    t[a] += excess

    def dimension(ch):
        return p**M.m * sum(len(orbit(y)) * e for y, e in ch.items())

    dims = dimension(Q[x]), dimension(Q[a]), dimension(t)
    assert dims == (88963223400, 286978140, 89537179680)
    assert dims[2] - dims[0] == excess * dims[1] == 573956280
    assert tuple(i // (p**M.m) for i in dims) == (6200, 20, 6240)
    # Reassemble the entire tilting block without using the excess.
    total = Counter()
    for y, g in G.items():
        if y == x:
            continue
        v = tuple(i // p for i in y)
        a0 = tuple(i % p for i in y)
        for u, k in Q[a0].items():
            for j, h in plus_orbits(u, v, p).items():
                total[j] += g * k * h
            if sum(v) == 2:
                total[u] += n * g * k
    independently = Counter(mult)
    independently.subtract(total)
    assert all(independently[y] == t[y] for y in set(independently) | set(t))
    print(
        "Projective and tilting dimensions:", dims, "excess copies:", excess, flush=True
    )


def rank_sweep(n, p):
    """All restricted shifts. Use the principal regular block for SL5 at 5."""
    root_tests(n, p)
    S = (p - 1,) * (n - 1)
    full = up = tests = weights = pairs = positive = 0
    exceptions = []
    for x in product(range(p), repeat=n - 1):
        if (n, p) == (5, 5) and residue(x, p) != residue(S, p):
            continue
        weights += 1
        labels = linked_below(x, p)
        partition_check(x, p, labels)
        for y in labels:
            if x == y:
                continue
            pairs += 1
            a = tuple(t % p for t in y)
            assert a != x
            if n == p == 5:
                assert residue(a, p) == residue(S, p)
            if min(differences(x, y)) == 0:
                continue
            assert sum(x) > sum(y) >= sum(a)
            full += 1
            positive += int(max(y) >= p)
            if not upward(x, y, p):
                continue
            up += 1
            if (x, y) > (x[::-1], y[::-1]):
                continue
            tests += 1
            d, k, r, h, _g, f = Module(x, p).experiment(y)
            assert r - f == h, (x, y, d, k, r, h, f)
            if f:
                exceptions.append((name(x), name(y), r, h, f))
    assert exceptions == {
        (5, 3): [("2222", "0110", 29, 25, 4)],
        (5, 5): [
            ("3443", "1111", 361, 349, 12),
            ("4444", "1111", 551, 443, 108),
            ("4444", "1116", 183, 171, 12),
            ("4444", "2112", 149, 137, 12),
        ],
        (6, 2): [("11111", "00100", 34, 24, 10)],
    }.get((n, p), [])
    stats = (weights, pairs, full, positive, up, tests)
    print(f"A{n - 1} p={p}", stats, exceptions, flush=True)
    return stats


def main():
    witness()
    counts = {
        (4, 2): (8, 1, 1, 0, 0, 0),
        (4, 3): (27, 15, 9, 0, 1, 1),
        (4, 5): (125, 149, 87, 1, 10, 7),
        (5, 2): (16, 7, 3, 0, 1, 1),
        (5, 3): (81, 145, 60, 2, 21, 13),
        (5, 5): (24, 337, 197, 35, 60, 35),
        (6, 2): (32, 37, 12, 0, 7, 5),
    }
    for (n, p), expected in counts.items():
        assert rank_sweep(n, p) == expected
    root_tests(6, 3)
    print("PASS")


if __name__ == "__main__":
    main()
