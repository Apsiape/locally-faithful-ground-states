"""Exact Taylor jets of ground-state readings at the qubit product centre (open chains).

Unperturbed Hamiltonian H0 = sum_j n_j with n = |1><1| on open chains of
lengths N = k + J*R and N - 1, perturbed by V = sum of v on every window of
R+1 consecutive sites, where v is an arbitrary (R+1)-site matrix (a random
point of the complexified Hermitian direction space).

The rank-one Riesz projection P(s) of H0 + s V at the eigenvalue near 0 is
expanded by Kato's formula
   P^(n) = (-1)^(n+1) sum over k_1+...+k_(n+1) = n of
           S^(k_1) V S^(k_2) V ... V S^(k_(n+1)),
   S^(0) = -P0,  S^(m) = S^m,  S = Q H0^(-1) Q,
evaluated on the vacuum by a recursion; then tr(P O) = (b^T O a)/c with
a = P|vac>, b = P^T|vac>, c = <vac|P|vac>. The sum of the readings of all
windows of length k on the chain of length N, minus the same sum on the
chain of length N - 1, is the infinite-volume Taylor coefficient for every
order n with k + nR <= N (each connected cluster is counted once).
Readings are taken in the matrix-unit basis (all 4^k entries).

Usage:
  python jets_open.py float R k J
      compares P|vac> and the window sums with exact diagonalisation of the
      open chain for a random Hermitian v (complex floating point); the error
      ratios between s = 0.02 and s = 0.01 should be about 2^(J+1).
  python jets_open.py mod R k J rays p seed
      cumulative ranks, order by order, of the Taylor coefficients over F_p.

The output is one JSON line on standard output.
"""
import os
import sys
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import numpy as np


def prime_check(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


class Fp:
    def __init__(self, p):
        assert p < 2 ** 30 and prime_check(p)
        self.p = p

    def dot(self, A, B):
        p = self.p
        A = np.mod(A, p)
        B = np.mod(B, p)
        a1, a0 = A // 32768, A % 32768
        return np.mod(np.mod(np.mod(a1 @ B, p) * 32768, p) + np.mod(a0 @ B, p), p)

    def fix(self, x):
        return np.mod(x, self.p)

    def inverse(self, x):
        return pow(int(x) % self.p, self.p - 2, self.p)

    def times(self, c, x):
        return np.mod(np.mod(x, self.p) * (int(c) % self.p), self.p)


class Cx:
    p = None

    def dot(self, A, B):
        return A @ B

    def fix(self, x):
        return x

    def inverse(self, x):
        return 1.0 / x

    def times(self, c, x):
        return c * x


def apply_open(K, x, v, N, R):
    """apply the sum of v over windows s..s+R, s = 0..N-1-R, to a vector of length 2^N."""
    d = 2 ** (R + 1)
    out = np.zeros_like(x)
    for s in range(N - R):
        left, right = 2 ** s, 2 ** (N - s - R - 1)
        t = x.reshape(left, d, right).transpose(1, 0, 2).reshape(d, left * right)
        y = K.dot(v, t).reshape(d, left, right).transpose(1, 0, 2).reshape(-1)
        out = K.fix(out + y)
    return out


def occupation(N):
    idx = np.arange(2 ** N)
    w = np.zeros(2 ** N, dtype=np.int64)
    for b in range(N):
        w += (idx >> b) & 1
    return w


def kato_vacuum_series(K, v, N, R, J, w):
    """a_n = P^(n)|vac>, n = 0..J, via W(m,s) = sum_k S^(k) V W(m-1, s-k)."""
    dim = 2 ** N
    if K.p is None:
        Sdiag = np.where(w > 0, 1.0 / np.maximum(w, 1), 0.0)
        pw = [np.ones(dim)]
        for _ in range(J):
            pw.append(pw[-1] * Sdiag)
    else:
        inv_tab = np.array([0] + [K.inverse(m) for m in range(1, N + 1)], dtype=np.int64)
        Sdiag = inv_tab[w]
        pw = [np.ones(dim, dtype=np.int64)]
        for _ in range(J):
            pw.append(np.mod(pw[-1] * Sdiag, K.p))
    vac = np.zeros(dim, dtype=(np.complex128 if K.p is None else np.int64))
    vac[0] = 1

    def S_power(kk, y):
        if kk == 0:
            z = np.zeros_like(y)
            z[0] = K.fix(-y[0])
            return z
        z = K.fix(pw[kk] * y)
        z[0] = 0
        return z

    W = {(0, 0): vac}
    for s in range(1, J + 1):
        W[(0, s)] = np.zeros_like(vac)
    for m in range(1, J + 1):
        VW = {s: apply_open(K, W[(m - 1, s)], v, N, R) for s in range(J + 1)}
        for s in range(J + 1):
            acc = np.zeros_like(vac)
            for kk in range(0, s + 1):
                acc = K.fix(acc + S_power(kk, VW[s - kk]))
            W[(m, s)] = acc
    out = [vac]
    for n in range(1, J + 1):
        sign = 1 if n % 2 == 0 else -1
        out.append(K.fix(sign * W[(n, n)]))
    return out


def window_sum_series(K, v, N, R, k, J, w):
    a = kato_vacuum_series(K, v, N, R, J, w)
    b = kato_vacuum_series(K, v.T.copy(), N, R, J, w)
    c = [a[n][0] for n in range(J + 1)]
    dk = 2 ** k
    tot = [np.zeros((dk, dk), dtype=a[0].dtype) for _ in range(J + 1)]
    for s in range(N - k + 1):
        left, right = 2 ** s, 2 ** (N - s - k)
        A = [x.reshape(left, dk, right).transpose(1, 0, 2).reshape(dk, -1) for x in a]
        B = [x.reshape(left, dk, right).transpose(1, 0, 2).reshape(dk, -1) for x in b]
        num = []
        for n in range(J + 1):
            acc = np.zeros((dk, dk), dtype=a[0].dtype)
            for i in range(n + 1):
                acc = K.fix(acc + K.dot(A[n - i], B[i].T))
            num.append(acc)
        q = []
        for n in range(J + 1):
            acc = num[n]
            for m in range(1, n + 1):
                acc = K.fix(acc - K.times(c[m], q[n - m]))
            q.append(K.fix(K.times(K.inverse(c[0]), acc)))
        for n in range(J + 1):
            tot[n] = K.fix(tot[n] + q[n])
    return tot


def rank_profile(K, batches, ncols):
    """cumulative rank of row batches over F_p by Gaussian elimination."""
    p = K.p
    basis = np.zeros((0, ncols), dtype=np.int64)
    prof = []
    for rows in batches:
        X = np.mod(np.array(rows, dtype=np.int64), p)
        M = np.vstack([basis, X]) if basis.shape[0] else X
        M = M.copy()
        r = 0
        for col in range(ncols):
            if r == M.shape[0]:
                break
            nz = np.nonzero(M[r:, col])[0]
            if len(nz) == 0:
                continue
            piv = r + int(nz[0])
            M[[r, piv]] = M[[piv, r]]
            M[r] = np.mod(M[r] * K.inverse(M[r, col]), p)
            f = M[:, col].copy()
            f[r] = 0
            M = np.mod(M - np.mod(f.reshape(-1, 1) * M[r].reshape(1, -1), p), p)
            r += 1
        basis = M[:r]
        prof.append(int(r))
    return prof


def main():
    mode = sys.argv[1]
    R, k, J = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    N = k + J * R
    if mode == "float":
        K = Cx()
        rng = np.random.default_rng(777)
        d = 2 ** (R + 1)
        G = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        v = (G + G.conj().T) / 2
        w = occupation(N)
        a = kato_vacuum_series(K, v, N, R, J, w)
        dim = 2 ** N
        Vm = np.zeros((dim, dim), dtype=complex)
        for i in range(dim):
            e = np.zeros(dim, dtype=complex)
            e[i] = 1
            Vm[:, i] = apply_open(K, e, v, N, R)
        devs = []
        for lam in (2e-2, 1e-2):
            ev, U = np.linalg.eigh(np.diag(w.astype(float)) + lam * Vm)
            g = U[:, 0]
            exact = g * np.conj(g[0])
            ser = sum((lam ** n) * a[n] for n in range(J + 1))
            devs.append(float(np.max(np.abs(exact - ser))))
        tot = window_sum_series(K, v, N, R, k, J, w)
        dev_ws = []
        for lam in (2e-2, 1e-2):
            ev, U = np.linalg.eigh(np.diag(w.astype(float)) + lam * Vm)
            g = U[:, 0]
            dk = 2 ** k
            acc = np.zeros((dk, dk), dtype=complex)
            for s in range(N - k + 1):
                left, right = 2 ** s, 2 ** (N - s - k)
                G2 = g.reshape(left, dk, right).transpose(1, 0, 2).reshape(dk, -1)
                acc += G2 @ G2.conj().T
            ser = sum((lam ** n) * tot[n] for n in range(J + 1))
            dev_ws.append(float(np.max(np.abs(acc - ser))))
        print(json.dumps({"program": "jets_open", "mode": "float", "R": R, "k": k, "J": J, "N": N,
                          "P_vac_dev": devs, "P_vac_ratio": devs[0] / devs[1],
                          "window_sum_dev": dev_ws, "window_ratio": dev_ws[0] / dev_ws[1],
                          "expected_ratio": 2.0 ** (J + 1)}), flush=True)
        return
    rays, p, seed = int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
    K = Fp(p)
    rng = np.random.default_rng(seed)
    d = 2 ** (R + 1)
    wN, wM = occupation(N), occupation(N - 1)
    batches = [[] for _ in range(J)]
    violations = 0
    for _ in range(rays):
        v = rng.integers(0, p, size=(d, d), dtype=np.int64)
        tN = window_sum_series(K, v, N, R, k, J, wN)
        tM = window_sum_series(K, v, N - 1, R, k, J, wM)
        for n in range(1, J + 1):
            D = np.mod(tN[n] - tM[n], p)
            # an infinite-volume coefficient kills the identity and translation differences
            if int(np.mod(np.trace(D), p)) != 0:
                violations += 1
            if k > 1:
                Dt = D.reshape(2, 2 ** (k - 1), 2, 2 ** (k - 1))
                f1 = np.mod(Dt[0, :, 0, :] + Dt[1, :, 1, :], p)
                Dt2 = D.reshape(2 ** (k - 1), 2, 2 ** (k - 1), 2)
                f2 = np.mod(Dt2[:, 0, :, 0] + Dt2[:, 1, :, 1], p)
                if not np.array_equal(f1, f2):
                    violations += 1
            batches[n - 1].append(D.flatten())
    prof = rank_profile(K, batches, 4 ** k)
    print(json.dumps({"program": "jets_open", "R": R, "k": k, "J": J, "N": N, "rays": rays, "p": p,
                      "seed": seed, "cumulative_rank_by_order": prof,
                      "full_rank": 3 * 4 ** (k - 1), "consistency_violations": violations}), flush=True)


if __name__ == "__main__":
    main()
