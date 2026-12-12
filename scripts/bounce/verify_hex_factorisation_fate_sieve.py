"""verify_hex_factorisation_fate_sieve.py -- which channel carries the inner-disc association between T and the local
Eisenstein-prime count under Family A mu = 2, rho = 1?   (companion of verify_hex_factorisation_fate.py)

verify_hex_factorisation_fate.py finds, for the claim's rule A1 and N <= 16875 (R = 150, unit classes), partial
r(T residual, local prime excess) = -0.12 at z = -3.6 against a grid-shuffle null that preserves density, smoothness
and the 2- and pi-sieve, while the independent rule A2 (mu = 2 - w) shows nothing on the same prime field.  A prime
field differs from a shuffled one in two ways: (i) the residue-class SIEVE by the other small Eisenstein primes
(p7, p7bar, p13, p13bar, 5, p19, ...; which neighbours of z can be prime is a function of z mod those primes), and
(ii) the "deep" arithmetic of which sieve survivors are actually prime.  T cannot read (i) through the rule (it reads
z mod 3 and pi-divisibility only), so an association through (i) would be a finite-window confound, and one through
(ii) would be either chance or something new.

Tests (R = 150, Family-A rules A1 mu=2 rho=1 and A2 mu=2-w rho=-w^2, unit classes, controls poly3(log N) + z mod 27 x v_pi,
analysis sets: inner disc N <= 16875 and the whole R = 150 window):
 1. point-level residue indicators [p | z] for p in {2, p7, p7bar, p13, p13bar, 5, p19, p19bar} and the primitivity
    indicator [gcd(a, b) = 1]: partial correlation with the T residual, iid z and a Bartlett-corrected z that accounts
    for the lattice autocorrelation of both fields.
 2. sieve-survivor fields S_Q(z) = [z coprime to every Eisenstein prime of norm <= Q], Q = 4, 13, 50, 150: the local
    count of survivors lcS_Q (a deterministic function of z's residues and position) and its partial correlation with
    the T residual -- the "residue channel" in isolation.
 3. pseudo-prime fields: S_Q times an independent coin whose probability per fine norm bin matches the real prime
    density among survivors (100 draws); the distribution of partial r(T residual, lc_excess of the pseudo-primes)
    against the real value.  If the real value sits inside this distribution the association is carried by the sieve;
    if the pseudo-prime distribution is centred at 0 with the real value far outside, the association needs (ii).
Output: stdout and verify_hex_factorisation_fate_sieve.json.  Run time ~ 2-3 minutes.
"""
from __future__ import annotations
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, mul, norm, pi_divides, div_pi
from modulus_scan import conj
import hex_factorisation_fate as H
from hex_factorisation_fate_followup import valuation, two_divides, div2, lc_excess_of, NEIGH6
import verify_hex_factorisation_fate as V

OUT = os.path.dirname(os.path.abspath(__file__)); SEED = 11; RES = {}
def log(*a): print(*a, flush=True)

R = 150; pad = 13; maxN = 3 * (R + pad) ** 2 + 10
ar = H.EisArith(maxN); g, S = H.prime_grid(R, pad, ar)
nS = 2 * S + 1
A, Bv = np.meshgrid(np.arange(-S, S + 1), np.arange(-S, S + 1), indexing="ij")
Ng = (A * A - A * Bv + Bv * Bv).astype(np.int64); vg = Ng > 0; lNg = np.log(np.where(vg, Ng, 1.0))

def divides_grid(p, q):
    """[p | z] on the padded grid for a split Eisenstein prime p = (c, d) of norm q: z * conj(p) = 0 mod q."""
    c, d = p; cc, dd = c - d, -d                      # conj(p)
    x = A * cc - Bv * dd; y = A * dd + Bv * cc - Bv * dd
    return (x % q == 0) & (y % q == 0)

def eis_primes_upto(Q):
    """list of (name, indicator grid) for the Eisenstein primes of norm <= Q, one per associate class."""
    out = [("pi(3)", (A + Bv) % 3 == 0)]
    for q in range(2, Q + 1):
        if not ar.isp[q]: continue
        if q % 3 == 2 and q * q <= Q: out.append(("%d(inert,N=%d)" % (q, q * q), (A % q == 0) & (Bv % q == 0)))
        elif q % 3 == 1 and q <= Q:
            p = ar.rep[q]; out.append(("p%d" % q, divides_grid(p, q))); out.append(("p%dbar" % q, divides_grid(conj(p), q)))
    return out

def gcd_grid():
    gg = np.gcd(np.abs(A), np.abs(Bv)); return gg == 1

def setup_rule(mu, rho):
    step, fate, land, cycles = V.sweep_rule(mu, rho, R)
    rows, lc_grid = V.build_rows(R, ar, g, S, land, fate, with_conj=False)
    return rows, fate, land

def analysis(rows_all, subset_N):
    rows = [r for r in rows_all if subset_N is None or r["N"] <= subset_N]
    n = len(rows); y = H.cols(rows, "T"); Nz = H.cols(rows, "N"); logN = np.log(Nz); X0 = H.poly3(logN)
    gl = H.relabel(H.relabel(H.cols(rows, "c27", int)) * 16 + np.minimum(H.cols(rows, "vpi", int), 15))
    r1 = V.fwl_project(y, X0, gl)
    ia = np.array([r["z"][0] for r in rows]) + S; ib = np.array([r["z"][1] for r in rows]) + S       # padded-grid indices of the class reps
    return rows, n, y, logN, X0, gl, r1, ia, ib

def partial_of(x, r1, X0, gl):
    return H.corr(r1, V.resid_X(np.asarray(x, float)[:, None], X0, gl)[:, 0])

def bartlett_se(field_grid_T, field_grid_x, okmask, n):
    acT = V.lattice_autocorr(field_grid_T, okmask); acX = V.lattice_autocorr(field_grid_x, okmask)
    bf = V.bartlett_factor(acT, acX)
    return math.sqrt(max(bf, 0.05) / n), bf

for rname, mu, rho in (("A1 mu=2 rho=1", (2, 0), (1, 0)), ("A2 mu=2-w rho=-w2", (2, -1), (1, 1))):
    t0 = time.time()
    rows_all, fate, land = setup_rule(mu, rho)
    # T residual on the window grid (for Bartlett)
    nW = 2 * R + 1; Tg = np.full((nW, nW), np.nan)
    for (a, b), t in land.items():
        if abs(a) <= R and abs(b) <= R and fate[(a, b)] != -1: Tg[a + R, b + R] = t
    AW, BW, NW, vW, lNW, _ = V.grid_geometry(R)
    for sname, subset_N in (("disc N<=16875", 16875), ("window R=150", None)):
        rows, n, y, logN, X0, gl, r1, ia, ib = analysis(rows_all, subset_N)
        okg = vW & ~np.isnan(Tg) & ((NW <= subset_N) if subset_N else True)
        glg = H.relabel((((AW % 27) * 27 + BW % 27) * 16 + np.minimum(V.v3_of(np.where(vW, NW, 1)), 15))[okg])
        rT = np.full((nW, nW), np.nan); rT[okg] = V.fwl_project(Tg[okg], H.poly3(lNW[okg]), glg)
        key = "%s | %s" % (rname, sname); out = dict(n_classes=int(n)); log("\n=== %s: %d unit classes ===" % (key, n))
        # 1. point-level residue indicators
        inds = eis_primes_upto(19) + [("primitive gcd(a,b)=1", gcd_grid())]
        res1 = {}
        log("  [1] partial corr(T resid, [p | z]) with iid z and Bartlett-corrected z:")
        for nm, G in inds:
            if nm.startswith("pi("): continue                      # pi-divisibility is in the controls
            x = G[ia, ib].astype(float)
            if x.std() == 0: continue
            r = partial_of(x, r1, X0, gl)
            xg = np.full((nW, nW), np.nan); xg[okg] = G[S - R: S + R + 1, S - R: S + R + 1][okg]
            se_b, bf = bartlett_se(rT, xg, okg, n)
            res1[nm] = dict(r=r, frac=float(x.mean()), z_iid=r * math.sqrt(n), z_bartlett=r / se_b, bartlett_factor=bf)
            log("     %-22s frac %.3f  r=%+.4f  z_iid=%+.2f  z_bartlett=%+.2f (factor %.2f)" % (nm, x.mean(), r, r * math.sqrt(n), r / se_b, bf))
        out["residue_indicators"] = res1
        # 2./3. sieve survivors and pseudo-primes
        res2 = {}; res3 = {}
        lc_real = H.cols(rows, "lc"); r_real = partial_of(lc_excess_of(lc_real, logN), r1, X0, gl)
        nbins = max(10, int(vg.sum() // 1000)); nb = np.zeros((nS, nS), int); nb[vg] = H.norm_bins(lNg[vg], nbins)
        rng = np.random.default_rng(SEED)
        log("  [2]/[3] real primes: partial r(lc_excess) = %+.4f.  Sieve survivors S_Q and density-matched pseudo-primes:" % r_real)
        for Q in (4, 13, 50, 150):
            Sg = vg.copy()
            for nm, G in eis_primes_upto(Q): Sg &= ~G
            Sg |= (g == 1)                                            # the primes themselves survive their own sieve
            lcS = V.lc_from_padded(Sg.astype(float), S, R)[ia - (S - R), ib - (S - R)]
            rS = partial_of(lc_excess_of(lcS, logN), r1, X0, gl)
            # pseudo-primes: coin per fine norm bin with P = primes / survivors in that bin
            cnt_s = np.bincount(nb[Sg & vg], minlength=nbins).astype(float); cnt_p = np.bincount(nb[(g == 1) & vg], minlength=nbins).astype(float)
            prob = np.where(cnt_s > 0, cnt_p / np.maximum(cnt_s, 1), 0.0)
            draws = []
            for k in range(100):
                P = (Sg & (rng.random((nS, nS)) < prob[nb])).astype(float)
                lcP = V.lc_from_padded(P, S, R)[ia - (S - R), ib - (S - R)]
                draws.append(partial_of(lc_excess_of(lcP, logN), r1, X0, gl))
            draws = np.array(draws)
            res2["Q=%d" % Q] = dict(survivor_frac=float(Sg[vg].mean()), r_lcS=rS, z_iid=rS * math.sqrt(n))
            res3["Q=%d" % Q] = dict(mean=float(draws.mean()), sd=float(draws.std()), p2p5=float(np.percentile(draws, 2.5)), p97p5=float(np.percentile(draws, 97.5)),
                                   z_real_vs_pseudo=float((r_real - draws.mean()) / draws.std()), p_real_vs_pseudo=float((np.abs(draws - draws.mean()) >= abs(r_real - draws.mean())).mean()))
            log("     Q=%3d: survivors %.3f of points | deterministic survivor count: r=%+.4f (z_iid %+.2f) | pseudo-primes (100 draws): mean %+.4f sd %.4f [%+.4f, %+.4f] -> real value at z %+.2f"
                % (Q, Sg[vg].mean(), rS, rS * math.sqrt(n), draws.mean(), draws.std(), np.percentile(draws, 2.5), np.percentile(draws, 97.5), res3["Q=%d" % Q]["z_real_vs_pseudo"]))
        out["real_lc_partial"] = r_real; out["survivor_counts"] = res2; out["pseudo_primes"] = res3
        RES[key] = out
    log("  %.0fs" % (time.time() - t0))
fn = os.path.join(OUT, "verify_hex_factorisation_fate_sieve.json"); json.dump(RES, open(fn, "w"), indent=1, default=float); log("wrote", fn)
