"""Exact Taylor jets of ground-state readings at the qubit product centre (periodic ring).

Unperturbed Hamiltonian H0 = sum_j n_j with n = |1><1| on a ring of length
L = k + J*R + 1, perturbed by V = sum_x tau_x v, where v is an arbitrary
(R+1)-site matrix (a random point of the complexified Hermitian direction
space). No connected cluster of order at most J wraps around the ring.

Right and left eigenvector series of H0 + s V are computed by
Rayleigh-Schroedinger perturbation theory with intermediate normalisation
(the left series uses the transpose of v); the reading of an observable O on
sites 0..k-1 is <l|O|r>/<l|r>, expanded as a quotient of power series in s.
Readings are taken in the word basis {I, X, Z, XZ}^k with a non-identity first
letter, a basis of k-site observables modulo constants and translation
differences (dimension 3*4^(k-1)).

Usage:
  python jets_ring.py float R k J
      compares the series with exact diagonalisation on the same ring for a
      random Hermitian v (complex floating point); the error ratio between
      s = 0.02 and s = 0.01 should be about 2^(J+1).
  python jets_ring.py mod R k J rays p seed
      cumulative ranks, order by order, of the Taylor coefficients of the
      readings over F_p for the given number of random integer rays.

The output is one JSON line on standard output.
"""
import os
import sys
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import itertools
import json
import numpy as np


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


class ModField:
    """Arithmetic in F_p with numpy int64 arrays (p < 2^30)."""
    def __init__(self, p):
        assert p < 2 ** 30 and is_prime(p)
        self.p = p
        self.dtype = np.int64

    def red(self, a):
        return np.mod(a, self.p)

    def mm(self, A, B):
        # exact (A @ B) mod p: split A into 15-bit halves to avoid overflow
        A = np.mod(A, self.p).astype(np.int64)
        B = np.mod(B, self.p).astype(np.int64)
        hi = A >> 15
        lo = A & ((1 << 15) - 1)
        t_hi = np.mod(hi @ B, self.p)
        t_lo = np.mod(lo @ B, self.p)
        return np.mod(np.mod(t_hi * (1 << 15), self.p) + t_lo, self.p)

    def scal(self, c, vec):
        return np.mod(np.mod(vec, self.p) * (int(c) % self.p), self.p)


class FloatField:
    p = None
    dtype = np.complex128

    def red(self, a):
        return a

    def mm(self, A, B):
        return A @ B

    def scal(self, c, vec):
        return c * vec


def apply_ring(F, vec, v, L, R):
    """sum_x tau_x v applied to vec (tensor of shape (2,)*L), ring geometry."""
    d = 2 ** (R + 1)
    out = np.zeros_like(vec)
    for x in range(L):
        sites = [(x + i) % L for i in range(R + 1)]
        t = np.moveaxis(vec, sites, list(range(R + 1)))
        shp = t.shape
        t2 = F.mm(v, t.reshape(d, -1)).reshape(shp)
        out = F.red(out + np.moveaxis(t2, list(range(R + 1)), sites))
    return out


def weights(L):
    """number of occupied sites of each basis configuration, shape (2,)*L."""
    idx = np.arange(2 ** L)
    w = np.zeros(2 ** L, dtype=np.int64)
    for b in range(L):
        w += (idx >> b) & 1
    return w.reshape((2,) * L)


def rs_series(F, v, L, R, J, invw):
    """Rayleigh-Schroedinger series r_0..r_J with <vac|r_j> = 0 for j >= 1."""
    vac = np.zeros((2,) * L, dtype=F.dtype)
    vac[(0,) * L] = 1
    r = [vac]
    E = [0]
    for j in range(1, J + 1):
        Vr = apply_ring(F, r[j - 1], v, L, R)
        E.append(Vr[(0,) * L])
        rhs = F.red(-Vr)
        for i in range(1, j):
            rhs = F.red(rhs + F.scal(E[i], r[j - i]))
        rhs[(0,) * L] = 0
        rj = F.red(rhs * invw)
        rj[(0,) * L] = 0
        r.append(rj)
    return r


def series_quotient(F, num, den):
    """coefficients of num/den for power series with den[0] = 1."""
    q = []
    for n in range(len(num)):
        acc = num[n]
        for m in range(1, n + 1):
            if F.p:
                acc = F.red(acc - F.scal(den[m], q[n - m]))
            else:
                acc = acc - den[m] * q[n - m]
        q.append(F.red(acc))
    return q


def word_matrix(k):
    """rows: transposed flattened words with non-identity first letter."""
    I = np.array([[1, 0], [0, 1]], dtype=np.int64)
    X = np.array([[0, 1], [1, 0]], dtype=np.int64)
    Z = np.array([[1, 0], [0, -1]], dtype=np.int64)
    letters = [I, X, Z, X @ Z]
    rows = []
    for first in (1, 2, 3):
        for rest in itertools.product(range(4), repeat=k - 1):
            W = letters[first]
            for a in rest:
                W = np.kron(W, letters[a])
            rows.append(W.T.flatten())
    return np.array(rows, dtype=np.int64)


def readings(F, r, l, k, J):
    """Taylor coefficients Q_n of the reduced transition matrix on sites 0..k-1."""
    dk = 2 ** k
    rr = [x.reshape(dk, -1) for x in r]
    ll = [x.reshape(dk, -1) for x in l]
    num = []
    for n in range(J + 1):
        acc = np.zeros((dk, dk), dtype=F.dtype)
        for i in range(n + 1):
            acc = F.red(acc + F.mm(rr[n - i], ll[i].T))
        num.append(acc)
    if F.p is None:
        den = [num[n].trace() for n in range(J + 1)]
        assert abs(den[0] - 1) < 1e-12
    else:
        den = [int(np.mod(np.trace(num[n]), F.p)) for n in range(J + 1)]
        assert den[0] == 1
    return series_quotient(F, num, den)


class RowReducer:
    """Reduced row echelon basis over F_p, rows added in batches."""
    def __init__(self, F, ncols):
        self.F = F
        self.p = F.p
        self.B = np.zeros((0, ncols), dtype=np.int64)
        self.piv = []

    def add_batch(self, rows):
        p, F = self.p, self.F
        X = np.mod(np.array(rows, dtype=np.int64), p)
        if len(self.piv):
            X = np.mod(X - F.mm(X[:, self.piv], self.B), p)
        for i in range(X.shape[0]):
            nz = np.nonzero(X[i])[0]
            if len(nz) == 0:
                continue
            c = int(nz[0])
            inv = pow(int(X[i, c]), p - 2, p)
            row = np.mod(X[i] * inv, p)
            f = X[:, c].copy()
            f[i] = 0
            X = np.mod(X - np.mod(f.reshape(-1, 1) * row.reshape(1, -1), p), p)
            X[i] = 0
            if len(self.piv):
                g = self.B[:, c].copy()
                self.B = np.mod(self.B - np.mod(g.reshape(-1, 1) * row.reshape(1, -1), p), p)
            self.B = np.vstack([self.B, row.reshape(1, -1)])
            self.piv.append(c)

    def rank(self):
        return len(self.piv)


def main():
    mode = sys.argv[1]
    R, k, J = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    L = k + J * R + 1
    w = weights(L)
    if mode == "float":
        F = FloatField()
        rng = np.random.default_rng(12345)
        d = 2 ** (R + 1)
        A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        v = (A + A.conj().T) / 2
        invw = np.where(w > 0, 1.0 / np.maximum(w, 1), 0.0)
        r = rs_series(F, v, L, R, J, invw)
        l = rs_series(F, v.T, L, R, J, invw)
        Q = readings(F, r, l, k, J)
        dim = 2 ** L
        H0 = np.diag(w.flatten().astype(float))
        Vm = np.zeros((dim, dim), dtype=complex)
        for i in range(dim):
            e = np.zeros(dim, dtype=complex)
            e[i] = 1
            Vm[:, i] = apply_ring(F, e.reshape((2,) * L), v, L, R).flatten()
        assert np.allclose(Vm, Vm.conj().T)
        worst = []
        for lam in (2e-2, 1e-2):
            ev, U = np.linalg.eigh(H0 + lam * Vm)
            g = U[:, 0].reshape(2 ** k, -1)
            rho = g @ g.conj().T
            ser = sum((lam ** n) * Q[n] for n in range(J + 1))
            worst.append(float(np.max(np.abs(rho - ser))))
        print(json.dumps({"program": "jets_ring", "mode": "float", "R": R, "k": k, "J": J, "L": L,
                          "max_dev_s_0.02": worst[0], "max_dev_s_0.01": worst[1],
                          "ratio": worst[0] / worst[1], "expected_ratio": 2.0 ** (J + 1)}), flush=True)
        return
    rays, p, seed = int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
    F = ModField(p)
    invtab = np.array([0] + [pow(m, p - 2, p) for m in range(1, L + 1)], dtype=np.int64)
    invw = invtab[w]
    Wm = word_matrix(k)
    ncols = Wm.shape[0]
    rng = np.random.default_rng(seed)
    d = 2 ** (R + 1)
    rows_by_order = {n: [] for n in range(1, J + 1)}
    violations = 0
    for _ in range(rays):
        v = rng.integers(0, p, size=(d, d), dtype=np.int64)
        r = rs_series(F, v, L, R, J, invw)
        l = rs_series(F, v.T.copy(), L, R, J, invw)
        Q = readings(F, r, l, k, J)
        for n in range(1, J + 1):
            M = Q[n]
            # translation consistency: the (k-1)-site reduction from the left
            # equals that from the right, and the trace (identity reading) is 0
            if k > 1:
                Mt = M.reshape(2, 2 ** (k - 1), 2, 2 ** (k - 1))
                first = np.mod(Mt[0, :, 0, :] + Mt[1, :, 1, :], p)
                Mt2 = M.reshape(2 ** (k - 1), 2, 2 ** (k - 1), 2)
                last = np.mod(Mt2[:, 0, :, 0] + Mt2[:, 1, :, 1], p)
                if not np.array_equal(first, last):
                    violations += 1
            if int(np.mod(np.trace(M), p)) != 0:
                violations += 1
            rows_by_order[n].append(F.mm(Wm, M.flatten().reshape(-1, 1)).flatten())
    red = RowReducer(F, ncols)
    profile = []
    for n in range(1, J + 1):
        red.add_batch(rows_by_order[n])
        profile.append(red.rank())
    print(json.dumps({"program": "jets_ring", "R": R, "k": k, "J": J, "L": L, "rays": rays, "p": p,
                      "seed": seed, "cumulative_rank_by_order": profile,
                      "full_rank": 3 * 4 ** (k - 1), "consistency_violations": violations}), flush=True)


if __name__ == "__main__":
    main()
