"""Skeptical verification of the 'cyclotomic-z5' symmetry claim (cyclotomic5.py, part (b0) + collatz identity).

Claim under test (build agent):
  T(z) = Minkowski-nearest point of O = Z[zeta5] to rho z, rho = pbar/p, is exactly unit- and Galois-equivariant
  (the four primes over q give conjugate maps) but not phi-equivariant; phi^-k T phi^k is rounding in the metric with
  weight ratio phi^{4k}; inequivalent conventions form a circle t in R+/phi^{4Z}; the Collatz form (mu = pbar,
  Minkowski-smallest residue, then /p) is rounding with weights |sigma_i p|^2 and E_{phi p} = phi^-1 E_p phi;
  T equals a Collatz-form rule for only 3 of 15 primes (q = 11, 31, 41); the field norm cannot pick the smallest
  residue (units phi^k have norm 1) 'so the trace metric is forced'.

Method (independent of the build agent's A4* decoder and of its float coset tables):
  * Every map here satisfies F(z + p w) = F(z) + pbar w (the kick depends only on z mod p), so an identity F == G on
    ALL of O reduces to the q residue classes n = 0..q-1 (O/pO = F_q is hit by the rational integers).  The class
    reduction itself is spot-checked on random z.
  * Exact brute-force nearest point: argmin over w in O of an INTEGER cost
        T      : trnorm(q w - r z)             (r = pbar^2 tau(p) tau^3(p), rho = r/q; trnorm(x) = Tr(x xbar))
        phi-conj: trnorm(phi^k (q w - r z))    (= metric with weight ratio phi^{4k}, exactly)
        Collatz: trnorm(p' w - pbar' z)        (p' = phi^k p; Minkowski-smallest residue c = p' w - pbar' z)
    over a coefficient box around the coordinate-rounded guess whose radius is certified per target from an explicit
    bound (coefficients <= C * Minkowski distance, C computed from the inverse embedding matrix; radius certified by
    the cost of the guess).  Ties = multiplicity of the minimum (all of them, not just among A4* candidates).
  * Circle-of-conventions check: for t on a grid of a fundamental domain of R+/phi^{4Z}, the weighted rounding map is
    piecewise constant; count distinct maps per prime (float costs on certified candidate sets, ties flagged).
  * Field-norm non-uniqueness: for a coset c + pO, c*phi^{m*j} (phi^m = 1 mod p) are infinitely many representatives of
    equal |N|: check ord(phi mod p) and the congruence exactly.
Outputs: verify_cyclotomic-z5_1.log / .json in this directory.  Reads cyclotomic5.py (import only; nothing it writes is
touched: its log() is replaced before any call).  Nothing here is about the Collatz conjecture or RH.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/approximants/verify_cyclotomic-z5_1.py
"""
from __future__ import annotations
import os, sys, json, math, itertools, random, time
from collections import Counter
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cyclotomic5 as C  # noqa: E402

LOGP = os.path.join(HERE, "verify_cyclotomic-z5_1.log"); JSP = os.path.join(HERE, "verify_cyclotomic-z5_1.json")
_f = open(LOGP, "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); _f.write(s + "\n"); _f.flush()
C.log = lambda s="": None          # never let the build script write its own log from here

mul, conj, tau, trnorm = C.mul, C.conj, C.tau, C.trnorm
PHI, PHIINV, UNITS = C.PHI, C.PHIINV, C.UNITS
PHI_ = (1 + 5 ** 0.5) / 2

def mulmat(a):
    """integer 4x4 matrix M with M @ w = a*w in the power basis."""
    cols = [mul(a, e) for e in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]]
    return np.array(cols, dtype=np.int64).T

# embedding matrix coefficients -> R^4 (Re s1, Im s1, Re s2, Im s2); Minkowski norm^2 = |E a|^2
EM = np.array([[C.PW1[k].real for k in range(4)], [C.PW1[k].imag for k in range(4)],
               [C.PW2[k].real for k in range(4)], [C.PW2[k].imag for k in range(4)]])
EMinv = np.linalg.inv(EM)
CBOUND = float(np.max(np.linalg.norm(EMinv, axis=1)))  # |a_k| <= CBOUND * |x|_M

def trn_vec(V):
    """trnorm for rows of an int64 array (N,4): 5|v|^2 - (sum v)^2 (with the 5th coordinate 0)."""
    return 5 * np.sum(V * V, axis=1) - np.sum(V, axis=1) ** 2

_BOX = {}
def box(R):
    if R not in _BOX:
        rng = np.arange(-R, R + 1)
        _BOX[R] = np.array(np.meshgrid(rng, rng, rng, rng, indexing="ij")).reshape(4, -1).T.astype(np.int64)
    return _BOX[R]
LOCAL = box(1)

LAST_SET = frozenset()
GT = 5 * np.eye(4, dtype=np.int64) - np.ones((4, 4), dtype=np.int64)   # trnorm(v) = v^T GT v (power basis)

def fincke_pohst(G, x0, bound):
    """all integer w with (w - x0)^T G (w - x0) <= bound (float Cholesky enumeration, 4 dims)."""
    R = np.linalg.cholesky(G).T            # G = R^T R, R upper triangular
    out = []; w = [0, 0, 0, 0]
    def rec(i, acc):
        s = sum(R[i, j] * (w[j] - x0[j]) for j in range(i + 1, 4))
        c = x0[i] - s / R[i, i]
        rad = math.sqrt(max(bound - acc, 0.0)) / R[i, i]
        for wi in range(math.ceil(c - rad), math.floor(c + rad) + 1):
            term = (R[i, i] * (wi - x0[i]) + s) ** 2
            if acc + term <= bound:
                w[i] = wi
                if i == 0: out.append(tuple(w))
                else: rec(i - 1, acc + term)
    rec(3, 0.0)
    return out

def argmin_exact(A, y):
    """argmin over integer w of the INTEGER cost trnorm(A w - y): float Fincke-Pohst with an inflated bound, then exact
    integer costs on every enumerated candidate.  Returns (w, multiplicity of the minimum, mincost, #enumerated)."""
    A = np.asarray(A, dtype=np.int64); y = np.asarray(y, dtype=np.int64)
    G = (A.T @ GT @ A).astype(float); x0 = np.linalg.solve(A.astype(float), y.astype(float))
    c0 = np.rint(x0).astype(np.int64)
    W = c0[None, :] + LOCAL
    costs = trn_vec(W @ A.T - y[None, :]); b = int(costs.min())
    cands = fincke_pohst(G, x0, b * (1 + 1e-7) + 1e-6)
    Wc = np.array(cands, dtype=np.int64)
    cc = trn_vec(Wc @ A.T - y[None, :]); m = int(cc.min()); idx = np.where(cc == m)[0]
    assert m <= b
    global LAST_SET
    LAST_SET = frozenset(tuple(int(v) for v in Wc[i]) for i in idx)
    return tuple(int(v) for v in Wc[idx[0]]), len(idx), m, len(cands)

class Rounder:
    """F(z) = argmin_w trnorm(A w - B z): A = q*phi^k (T, phi-conjugate) or p' (Collatz form)."""
    def __init__(self, Aelt, Belt):
        self.A = mulmat(Aelt); self.B = mulmat(Belt); self.maxmult = 1; self.maxR = 0
    def __call__(self, z):
        y = self.B @ np.array(z, dtype=np.int64)
        w, mult, m, ncand = argmin_exact(self.A, y)
        self.maxmult = max(self.maxmult, mult); self.maxR = max(self.maxR, ncand)
        return w, mult

def weighted_round(r, q, t, z):
    """nearest O-point to (r z)/q in the metric t|x1|^2 + |x2|^2 (float costs, Fincke-Pohst-complete); returns (w, gap)."""
    D = np.diag([t, t, 1.0, 1.0]); G = EM.T @ D @ EM
    x0 = np.array(mul(r, z), dtype=float) / q
    c0 = np.rint(x0).astype(np.int64)
    def Q(w): v = np.asarray(w, float) - x0; return float(v @ G @ v)
    b = min(Q(c0 + d) for d in LOCAL)
    cands = fincke_pohst(G, x0, b * (1 + 1e-6) + 1e-9)
    cs = sorted((Q(w), w) for w in cands)
    gap = cs[1][0] - cs[0][0] if len(cs) > 1 else float("inf")
    return tuple(int(v) for v in cs[0][1]), gap

def scal(k, x): return tuple(k * v for v in x)

def main():
    t0 = time.time(); out = {}
    qs = [q for q in range(11, 282) if q % 5 == 1 and C.is_prime(q)]
    log("primes q = 1 mod 5, q <= 281: %s (%d)" % (qs, len(qs)))
    P = {q: C.setup_prime(q) for q in qs}
    res = {}
    for q in qs:
        pr = P[q]; p = pr["p"]; r = pr["r"]; pbar = conj(p)
        assert mul(r, p) == scal(q, pbar)
        assert C.fieldnorm(p) == q
        Tex = Rounder(scal(q, (1, 0, 0, 0)), r)                     # exact T
        Tbuild, st = C.make_T(r, q)                                 # build agent's A4* decoder
        classes = [(n, 0, 0, 0) for n in range(q)]
        Tn = {}; ties = 0; dec_bad = 0
        for z in classes:
            w, mult = Tex(z); Tn[z] = w; ties += (mult > 1); dec_bad += (Tbuild(z) != w)
        # class reduction sanity: T(z + p w) == T(z) + pbar w on random z, and decoder vs exact on random z
        random.seed(q); red_bad = 0; dec_bad_rand = 0; nr = 300
        for _ in range(nr):
            z = tuple(random.randint(-60, 60) for _ in range(4)); w0 = tuple(random.randint(-9, 9) for _ in range(4))
            Tz, mz = Tex(z); Tz2, _ = Tex(C.add(z, mul(p, w0)))
            red_bad += (Tz2 != C.add(Tz, mul(pbar, w0))); dec_bad_rand += (Tbuild(z) != Tz); ties += 0
        # unit equivariance on all of O (via classes): T(u n) == u T(n)
        unit_bad = 0; unit_ties = 0
        for z in classes:
            for u in UNITS:
                w, mult = Tex(mul(u, z)); unit_ties += (mult > 1); unit_bad += (w != mul(u, Tn[z]))
        # Galois: T_{tau p}(tau z) == tau T_p(z); classes n are tau-fixed
        Ttau = Rounder(scal(q, (1, 0, 0, 0)), C.rho_numerator(tau(p)))
        Tbar = Rounder(scal(q, (1, 0, 0, 0)), C.rho_numerator(conj(p)))
        Ttau3 = Rounder(scal(q, (1, 0, 0, 0)), C.rho_numerator(tau(tau(tau(p)))))
        gal_bad = sum(1 for z in classes if Ttau(z)[0] != tau(Tn[z]))
        bar_bad = sum(1 for z in classes if Tbar(z)[0] != conj(Tn[z]))
        tau3_bad = sum(1 for z in classes if Ttau3(z)[0] != tau(tau(tau(Tn[z]))))
        # phi (non-)equivariance density = #classes with T(phi n) != phi T(n), over q
        phi_bad = sum(1 for z in classes if Tex(mul(PHI, z))[0] != mul(PHI, Tn[z]))
        phiinv_bad = sum(1 for z in classes if Tex(mul(PHIINV, z))[0] != mul(PHIINV, Tn[z]))
        # phi-conjugacy identity: phi^-k T(phi^k n) == argmin trnorm(phi^k (q w - r n))   (k = 1, 2, -1)
        conj_bad = {}
        for k in (1, 2, -1):
            pk = C.phi_pow(k); pki = C.phi_pow(-k)
            Wk = Rounder(scal(q, pk), mul(pk, r))       # cost trnorm(phi^k q w - phi^k r z): weight ratio phi^{4k}
            conj_bad[k] = sum(1 for z in classes if mul(pki, Tex(mul(pk, z))[0]) != Wk(z)[0])
        # Collatz form with generator p_k = phi^k p: E_k(z) = argmin_w trnorm(p_k w - pbar_k z); compare with T and with
        # the build agent's make_collatz_composite; count classes where E_k != T
        diffs = {}; ecomp_bad = {}; eties = {}; rdiffs = {}; esets = {}; tie_example = None
        for k in range(-2, 3):
            pk = mul(C.phi_pow(k), p); Ek = Rounder(pk, conj(pk))
            vals = {}; mt = 0; sets = {}
            for z in classes:
                w, mult = Ek(z); vals[z] = w; mt += (mult > 1); sets[z] = LAST_SET
                if mult > 1 and tie_example is None and k == 0:
                    tie_example = dict(n=z[0], minimisers=[list(x) for x in sorted(LAST_SET)],
                                       residues=[list(C.add(mul(pk, x), C.neg(mul(conj(pk), z)))) for x in sorted(LAST_SET)],
                                       trnorms=[trnorm(C.add(mul(pk, x), C.neg(mul(conj(pk), z)))) for x in sorted(LAST_SET)])
            esets[k] = sets
            eties[k] = mt
            diffs[k] = sum(1 for z in classes if vals[z] != Tn[z])
            rdiffs[k] = sum(1 for z in classes if Tn[z] not in sets[z])   # tie-robust: T(n) not among the minimisers
            if k in (0, 1):
                Eb = C.make_collatz_composite(pk, q)
                ecomp_bad[k] = sum(1 for z in classes if z != (0, 0, 0, 0) and Eb["E"](z) != vals[z])
            if k == 0: E0 = vals
            if k == 1:
                # E_{phi p}(z) == phi^-1 E_p(phi z) on classes
                Ep = Rounder(p, pbar)
                econj_bad = 0; econj_set_bad = 0
                for z in classes:
                    w0, _ = Ep(mul(PHI, z)); S0 = frozenset(mul(PHIINV, x) for x in LAST_SET)
                    econj_bad += (vals[z] != mul(PHIINV, w0)); econj_set_bad += (S0 != sets[z])
        tT = abs(C.s2(p)) ** 2 / abs(C.s1(p)) ** 2
        same = [k for k in diffs if diffs[k] == 0]; rsame = [k for k in rdiffs if rdiffs[k] == 0]
        res[q] = dict(p=list(p), classes=q, ties_T=ties, decoder_vs_exact_classes=dec_bad, decoder_vs_exact_random=dec_bad_rand,
                      class_reduction_fail=red_bad, unit_fail=unit_bad, unit_tests=10 * q, unit_ties=unit_ties,
                      galois_tau_fail=gal_bad, galois_conj_fail=bar_bad, galois_tau3_fail=tau3_bad,
                      phi_fail_classes=phi_bad, phiinv_fail_classes=phiinv_bad, phi_fail_density=phi_bad / q,
                      phi_conj_identity_fail=conj_bad, collatz_diff_by_k=diffs, collatz_ties_by_k=eties,
                      collatz_vs_build_composite_fail=ecomp_bad, E_phi_p_conj_fail=econj_bad, E_phi_p_conj_SETS_fail=econj_set_bad,
                      collatz_robust_diff_by_k=rdiffs, collatz_tie_example=tie_example, T_equals_collatz_k=same, T_equals_collatz_some_tiebreak_k=rsame,
                      log_phi4_tT=math.log(tT) / (4 * math.log(PHI_)), maxR=Tex.maxR)
        log("q=%-4d p=%-14s ties(T)=%d dec!=exact %d/%d+%d/%d red.fail %d | unit fail %d/%d | Galois tau/conj/tau3 fail %d/%d/%d | "
            "phi fail %d/%d=%.4f (phi^-1 %d) | phi-conj id fail %s | E_phi p conj fail %d | Collatz diffs k=-2..2 %s (ties %s) build-E fail %s | T==E for k in %s (log_phi4 tT %+.3f)"
            % (q, C.fmt(p), ties, dec_bad, q, dec_bad_rand, nr, red_bad, unit_bad, 10 * q, gal_bad, bar_bad, tau3_bad, phi_bad, q, phi_bad / q,
               phiinv_bad, conj_bad, econj_bad, [diffs[k] for k in range(-2, 3)], [eties[k] for k in range(-2, 3)], ecomp_bad, same,
               math.log(tT) / (4 * math.log(PHI_))))
        log("        tie-aware: #classes with T(n) NOT among the E_k minimisers, k=-2..2: %s; T == E_k for SOME tie-break in k = %s;"
            " E_{phi p} = phi^-1 E_p phi as minimiser SETS: %d failures; tie example (k=0): %s"
            % ([rdiffs[k] for k in range(-2, 3)], rsame, econj_set_bad, tie_example))
    out["per_prime"] = {str(q): v for q, v in res.items()}
    nsame = [q for q in qs if res[q]["T_equals_collatz_k"]]
    log("\nT == Collatz form (some k in -2..2) for q in %s  (%d of %d)" % (nsame, len(nsame), len(qs)))
    mins = [min(res[q]["collatz_diff_by_k"].values()) for q in qs if not res[q]["T_equals_collatz_k"]]
    log("min #differing classes over k, other primes: %s (range %d..%d)" % (mins, min(mins), max(mins)))
    rs = [q for q in qs if res[q]["T_equals_collatz_some_tiebreak_k"]]
    log("tie-aware: T == Collatz form for some k and some tie-break rule for q in %s (%d of %d)" % (rs, len(rs), len(qs)))
    rmins = [min(res[q]["collatz_robust_diff_by_k"].values()) for q in qs if not res[q]["T_equals_collatz_some_tiebreak_k"]]
    if rmins: log("tie-aware min #classes where T(n) is not a minimiser, other primes: %s (range %d..%d)" % (rmins, min(rmins), max(rmins)))
    nties = {q: res[q]["collatz_ties_by_k"][0] for q in qs}
    log("Collatz-form (k=0) tie classes per prime (non-unique Minkowski-smallest residue): %s" % nties)
    log("window percentages claimed 90.9 / 32.0 / 49.2 vs exact class densities: %s"
        % ["%d/%d=%.4f" % (res[q]["phi_fail_classes"], q, res[q]["phi_fail_density"]) for q in (11, 31, 61)])

    # ---------- circle of conventions: weighted rounding T_t, t = weight ratio on (|x1|^2, |x2|^2) ----------
    log("\n-- circle of conventions: distinct maps T_t over a fundamental domain t in [1, phi^4) (grid in log t) --")
    circ = {}
    for q in (11, 31, 41, 61):
        pr = P[q]; r = pr["r"]
        classes = [(n, 0, 0, 0) for n in range(q)]
        tabs = []; prev = None; changes = 0; ngrid = 400; near_ties = 0; mingap = float("inf")
        for i in range(ngrid):
            s = (i + 0.5) / ngrid; t = PHI_ ** (4 * s)
            tab = []
            for z in classes:
                w, gap = weighted_round(r, q, t, z); tab.append(w)
                if z != (0, 0, 0, 0): mingap = min(mingap, gap); near_ties += (gap < 1e-9)
            tab = tuple(tab)
            if tab != prev: changes += 1
            prev = tab; tabs.append(tab)
        distinct = len(set(tabs))
        # t = 1 (T itself) and t = phi^4 (phi-conjugate of T) must agree with the exact maps
        T1 = tuple(weighted_round(r, q, 1.0, z)[0] for z in classes)
        Tex = Rounder(scal(q, (1, 0, 0, 0)), r)
        t1_ok = all(T1[n] == Tex(classes[n])[0] for n in range(q))
        circ[q] = dict(grid=ngrid, distinct_maps=distinct, changes=changes, near_ties=near_ties, mingap=mingap, t1_matches_exact=t1_ok)
        log("   q=%-3d grid %d (midpoints): %d distinct maps T_t on the fundamental domain (%d changes along the grid, %d near-ties, min gap %.2e); "
            "float t=1 == exact T: %s" % (q, ngrid, distinct, changes, near_ties, mingap, t1_ok))
    out["circle"] = {str(k): v for k, v in circ.items()}
    log("   -> the 'circle' R+/phi^{4Z} parametrises conventions up to phi-conjugacy, but the map is piecewise constant in t:"
        " finitely many distinct maps per prime; pairwise inequivalence of these is NOT shown by the build agent.")

    # tau sends weight ratio t to 1/t (and p to tau p)
    q = 11; pr = P[q]; p = pr["p"]; rt = C.rho_numerator(tau(p)); tres = {}
    for t in (2.5, 0.3, 7.0):
        bad = sum(1 for n in range(q) if weighted_round(rt, q, 1 / t, (n, 0, 0, 0))[0] != tau(weighted_round(pr["r"], q, t, (n, 0, 0, 0))[0]))
        bad_same = sum(1 for n in range(q) if weighted_round(rt, q, t, (n, 0, 0, 0))[0] != tau(weighted_round(pr["r"], q, t, (n, 0, 0, 0))[0]))
        tres[t] = (bad, bad_same)
        log("   Galois tau, q=11, t=%.2f: T_{tau p, 1/t} == tau T_{p, t} tau^-1 fails on %d/%d classes; with the same t: fails on %d/%d"
            % (t, bad, q, bad_same, q))
    out["tau_inverts_t"] = {str(k): v for k, v in tres.items()}

    # ---------- field norm non-uniqueness: phi^m == 1 mod p => c phi^{m j} are equal-|N| reps of the coset of c ----------
    log("\n-- field norm as 'size': ord(phi mod p) and infinitely many equal-norm representatives --")
    fn = {}
    for q in (11, 31, 61):
        p = P[q]["p"]; dv, _ = C.divides_p(p, q)
        x = PHI; m = 1
        while not dv(C.add(x, (-1, 0, 0, 0))): x = mul(x, PHI); m += 1
        c = (1, 1, 0, 0); reps = [c]; y = c
        for j in range(3): y = mul(y, x); reps.append(y)
        same_coset = all(dv(C.add(rp, C.neg(c))) for rp in reps)
        norms = [C.fieldnorm(rp) for rp in reps]; trs = [trnorm(rp) for rp in reps]
        fn[q] = dict(ord_phi=m, same_coset=same_coset, norms=norms, trnorms=trs)
        log("   q=%-3d ord(phi mod p) = %d; c, c phi^m, c phi^2m, c phi^3m in one coset: %s; field norms %s; trace norms %s"
            % (q, m, same_coset, norms, trs))
    out["fieldnorm"] = {str(k): v for k, v in fn.items()}
    out["runtime_s"] = time.time() - t0
    with open(JSP, "w", encoding="utf-8") as f: json.dump(out, f, indent=1, default=str)
    log("\nwrote %s, %s (%.1f s)" % (LOGP, JSP, time.time() - t0))

if __name__ == "__main__":
    main()
