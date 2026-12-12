"""Skeptical verification of the resonance-cycles claim #3 (Fourier-mass bookkeeping of the tongue-model count).

CLAIM under test:  sum_{m>=1} |c_m| exceeds the exact signed sum sum_{m>=1} c_m = (c(0) - c_0)/2 by 3.9 % on the square
lattice (2715.29 vs 2613.88; negative mass 50.7 = 1.9 %) and 3.4 % on the hex (2147 vs 2077.0); hence the ratio
sum|c_m|_sq / sum|c_m|_hex = 1.265 "is" the c(0) ratio R^2/(4 kappa_sq^2) / (R^2/(6 kappa_hex^2)) = 1.245
= (6/4)(kappa_hex/kappa_sq)^2, "the saturated e = 1 count at theta = 0", not a difference in decay.

Checks (all numbers recomputed here, nothing taken from the build agent's log):
 1. Re-implement both tongue models (square: dirichlet_square.model_vec, kappa^2 = 1/6, 4 units; hex:
    item3a_fourier.model_count_vec = hecke_bias.model_count, kappa = 0.372, 6 units) WITHOUT importing those modules
    (dirichlet_square.py truncates its own log on import) and confirm they reproduce the cached 262144-point grids
    (gauss_model_grid_262144.npz, bounce/langlands_loop/item3_grid_262144.npz) exactly at sampled points.
 2. Recompute c_m on both grids with the half-cell phase; c_0, signed sum S = sum_{1<=m<G/2} c_m, Nyquist term,
    A = sum |c_m|, negative mass N; the exact decomposition A = S + 2N; c_0 + 2 S vs the model value c(0) (Fourier
    inversion at theta = 0, which is exact for the continuous function with summable coefficients -- check the
    discretisation error), and the discrete closed form sum_{|m|<G/2} c_m = (1/G) sum_k (-1)^k cot(pi (k+1/2)/G) c_k.
 3. c(0) formulae: R^2/(4 kappa_sq^2) and R^2/(6 kappa_hex^2); Voronoi second moments of Z[i] (1/6) and Z[w] (5/36)
    by numerical integration, so the "1.245" is diagnosed as the code's rounded kappa_hex = 0.372 vs sqrt(5/36) = 0.37268
    (geometric ratio exactly 5/4); gauss.kappa_rms on a moderate split prime as a lattice check of kappa_sq.
 4. Is c(0) a "saturated count"?  Compare with the window pool cap (2R+1)^2/units (max possible number of e = 1 classes
    in the sweep window) and with the model value at the smallest cached prime angle.
 5. Ratios: A_sq/A_hex, S_sq/S_hex, c(0)_sq/c(0)_hex, and the share of A carried by m <= 63 / 200 on each lattice.
Writes verify_resonance-cycles_3.log / .json.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_resonance-cycles_3.py
"""
import os, sys, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
HEXDIR = os.path.join(os.path.dirname(os.path.dirname(HERE)), "scripts", "bounce", "langlands_loop")
import gauss  # noqa: E402  (pure functions, no side effects on import)

LOG = os.path.join(HERE, "verify_resonance-cycles_3.log"); _f = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _f.write(s + "\n"); _f.flush()

R = 60; NWIN = (2 * R + 1) ** 2; E = 3000
KAPPA_SQ = math.sqrt(1 / 6); KAPPA_HEX = 0.372
out = {}


def model_square(theta, kappa=KAPPA_SQ):
    """Copy of dirichlet_square.model_vec (disc window, exclusion, 4 units)."""
    theta = np.asarray(theta, float); tot = np.zeros_like(theta); used = np.zeros_like(theta); k2 = kappa * kappa
    for e in range(1, E + 1):
        x = e * theta; d = 2.0 * np.sin(np.pi * np.abs(x - np.round(x)) / 4.0); d2 = d * d; tiny = d < 1e-12
        with np.errstate(divide="ignore", invalid="ignore"):
            raw = (1.0 - np.exp(-R * R * d2 / (e * k2))) / (4.0 * e * d2)
        raw = np.where(tiny, R * R / (4.0 * e * e * k2), raw)
        raw = raw * np.maximum(0.0, 1.0 - used); used = np.minimum(1.0, used + 4.0 * e * raw / NWIN); tot = tot + raw
    return tot


def model_hex(theta, kappa=KAPPA_HEX):
    """Copy of item3a_fourier.model_count_vec (= hecke_bias.model_count, 6 units)."""
    theta = np.asarray(theta, dtype=float); tot = np.zeros_like(theta); used = np.zeros_like(theta)
    for e in range(1, E + 1):
        x = e * theta; d = 2.0 * np.sin(np.pi * np.abs(x - np.round(x)) / 6.0); small = d < 1e-12; dd = np.where(small, 1.0, d)
        raw = np.where(small, R * R / (6.0 * e * e * kappa * kappa), (1.0 - np.exp(-R * R * dd * dd / (e * kappa * kappa))) / (6.0 * e * dd * dd))
        raw = raw * np.maximum(0.0, 1.0 - used); used = np.minimum(1.0, used + 6.0 * e * raw / NWIN); tot += raw
    return tot


def coeffs(cg, grid):
    """c_m = (1/G) sum_k c(theta_k) e^{-2 pi i m theta_k}, theta_k = k/G + grid[0]; complex (imag part reported)."""
    G = len(cg); F = np.fft.fft(cg) / G; m = np.arange(G); return F * np.exp(-2j * np.pi * m * grid[0])


def analyse(tag, grid, cg, model, units, kappa, cm_cached=None):
    G = len(cg); half = G // 2
    assert np.allclose(grid, (np.arange(G) + 0.5) / G), "grid is not the half-offset grid"
    # 1. model copy reproduces the cache
    idx = np.unique(np.concatenate([np.arange(0, 64), np.arange(0, G, G // 97), [half - 1, half, G - 1]]))
    rep = model(grid[idx]); d_rep = float(np.max(np.abs(rep - cg[idx])))
    log("  [%s] model copy vs cached grid at %d sample points: max |diff| = %.2e" % (tag, len(idx), d_rep))
    # 2. coefficients
    cmc = coeffs(cg, grid); cm = cmc.real; max_imag = float(np.max(np.abs(cmc.imag)))
    if cm_cached is not None:
        log("  [%s] cached 'cm' vs recomputed: max |diff| = %.2e" % (tag, float(np.max(np.abs(cm_cached - cmc)))))
    c0 = float(cm[0]); body = cm[1:half]; nyq = float(cm[half])
    S = float(body.sum()); A = float(np.abs(body).sum()); N = float(-body[body < 0].sum()); npos = int((body > 0).sum()); nneg = int((body < 0).sum())
    c_at_0 = float(model(np.array([0.0]))[0]); c_formula = R * R / (units * kappa * kappa)
    interp0 = c0 + 2 * S + nyq
    # discrete closed form of the trig interpolant at theta = 0 on the half-offset grid
    k = np.arange(G); closed = float(np.sum(((-1.0) ** k) / np.tan(np.pi * (k + 0.5) / G) * cg) / G)
    cum = np.cumsum(np.abs(body))
    res = dict(G=G, c0=c0, signed_sum=S, nyquist=nyq, abs_sum=A, neg_mass=N, n_pos=npos, n_neg=nneg, max_imag=max_imag, model_copy_maxdiff=d_rep,
               c_at_0_model=c_at_0, c_at_0_formula=c_formula, interpolant_at_0=interp0, closed_form_at_0=closed,
               identity_A_eq_S_plus_2N_resid=A - (S + 2 * N), lower_bound=(c_at_0 - c0) / 2, signed_vs_bound=S - (c_at_0 - c0) / 2,
               ratio_abs_over_signed=A / S, neg_frac=N / A,
               abs_partial={M: float(cum[M - 1]) for M in (12, 63, 200, 1000, 2000, 32767, half - 1)},
               pool_cap=NWIN / units, disc_cap=math.pi * R * R / units, c0_over_pool_cap=c_at_0 / (NWIN / units))
    log("  [%s] G = %d: c_0 = %.5f ; max |Im c_m| = %.1e ; Nyquist c_{G/2} = %.2e" % (tag, G, c0, max_imag, nyq))
    log("  [%s] c(0): model at theta = 0 = %.6f ; formula R^2/(%d kappa^2) = %.6f ; c_0 + 2 S + c_{G/2} = %.6f ; closed-form cot sum = %.6f  (discretisation error %.1e)"
        % (tag, c_at_0, units, c_formula, interp0, closed, interp0 - c_at_0))
    log("  [%s] S = sum_{1<=m<G/2} c_m = %.5f vs (c(0) - c_0)/2 = %.5f (diff %.1e) ; A = sum |c_m| = %.4f ; N = negative mass = %.4f (%.2f %% of A; %d negative / %d positive m)"
        % (tag, S, (c_at_0 - c0) / 2, S - (c_at_0 - c0) / 2, A, N, 100 * N / A, nneg, npos))
    log("  [%s] A - (S + 2N) = %.1e (exact decomposition) ; A/S = %.5f ; A partial sums: " % (tag, A - (S + 2 * N), A / S)
        + " ; ".join("m<=%d: %.2f (%.1f%%)" % (M, v, 100 * v / A) for M, v in res["abs_partial"].items()))
    log("  [%s] c(0) = %.1f vs pool cap (2R+1)^2/%d = %.1f (ratio %.3f) and disc cap pi R^2/%d = %.1f: the e = 1 term is NOT capped by the window"
        % (tag, c_at_0, units, NWIN / units, c_at_0 / (NWIN / units), units, math.pi * R * R / units))
    return res


t0 = time.time()
log("== 1-2. square lattice (gauss_model_grid_262144.npz) ==")
dS = np.load(os.path.join(HERE, "gauss_model_grid_262144.npz"))
sq = analyse("square", dS["grid"], dS["cg"], model_square, 4, KAPPA_SQ)
log("== 1-2. hex lattice (bounce/langlands_loop/item3_grid_262144.npz) ==")
dH = np.load(os.path.join(HEXDIR, "item3_grid_262144.npz"))
hx = analyse("hex", dH["grid"], dH["cg"], model_hex, 6, KAPPA_HEX, cm_cached=dH["cm"] if "cm" in dH.files else None)
# the hex 65536 grid used for the README's 2147
dH6 = np.load(os.path.join(HEXDIR, "item3_grid_65536.npz")); cm6 = coeffs(dH6["cg"], dH6["grid"]).real
hex65536_S32767 = float(np.abs(cm6[1:32768]).sum()); hex65536_c0 = float(cm6[0])
log("  [hex 65536 grid, the README's source] sum_{m<=32767} |c_m| = %.3f (README: 2147) ; c_0 = %.5f (README: 181.756)" % (hex65536_S32767, hex65536_c0))
out["square"] = sq; out["hex"] = hx; out["hex_65536"] = dict(S32767=hex65536_S32767, c0=hex65536_c0)

log("== 3. kappa: Voronoi second moments ==")
# unit square centred at 0 (Voronoi cell of Z[i]); regular hexagon with inradius 1/2 (Voronoi cell of Z[w], neighbour distance 1)
n = 4001; xs = (np.arange(n) + 0.5) / n - 0.5; X, Y = np.meshgrid(xs, xs, indexing="ij")
sq_m2 = float(np.mean(X * X + Y * Y))
# hexagon: |x| <= 1/2 ... use the three axis inequalities |x cos a + y sin a| <= 1/2 for a = 0, 60, 120 deg
L = 0.58; m = 4001; hs = (np.arange(m) + 0.5) / m * 2 * L - L; HX, HY = np.meshgrid(hs, hs, indexing="ij")
inside = np.ones_like(HX, bool)
for a in (0.0, math.pi / 3, 2 * math.pi / 3): inside &= np.abs(HX * math.cos(a) + HY * math.sin(a)) <= 0.5
hex_area = float(inside.mean() * (2 * L) ** 2); hex_m2 = float(np.mean((HX * HX + HY * HY)[inside]))
log("  unit square: <r^2> = %.6f (exact 1/6 = %.6f) -> kappa_sq = %.5f (code: sqrt(1/6) = %.5f)" % (sq_m2, 1 / 6, math.sqrt(sq_m2), KAPPA_SQ))
log("  hexagon inradius 1/2: area = %.6f (exact sqrt3/2 = %.6f), <r^2> = %.6f (exact 5/36 = %.6f) -> kappa_hex = %.5f (code: 0.372)" % (hex_area, math.sqrt(3) / 2, hex_m2, 5 / 36, math.sqrt(hex_m2)))
t1 = time.time(); q_test = 1009; p_test = gauss.gauss_rep(q_test); k_rms = gauss.kappa_rms(p_test)
log("  gauss.kappa_rms(p = %s, q = %d) = %.5f  (continuum sqrt(1/6) = %.5f ; %.1f s)" % (gauss.fmt(p_test), q_test, k_rms, KAPPA_SQ, time.time() - t1))
c0_sq_code = R * R / (4 * KAPPA_SQ ** 2); c0_hex_code = R * R / (6 * KAPPA_HEX ** 2); c0_hex_exact = R * R / (6 * 5 / 36)
out["kappa"] = dict(square_m2=sq_m2, hex_m2=hex_m2, hex_area=hex_area, kappa_rms_q1009=k_rms,
                    c0_sq=c0_sq_code, c0_hex_code_kappa=c0_hex_code, c0_hex_exact_kappa=c0_hex_exact,
                    ratio_code=c0_sq_code / c0_hex_code, ratio_exact=c0_sq_code / c0_hex_exact, ratio_formula=1.5 * (KAPPA_HEX / KAPPA_SQ) ** 2)
log("  c(0): square R^2/(4/6) = %.2f ; hex R^2/(6 * 0.372^2) = %.2f (code) vs R^2/(6 * 5/36) = %.2f (exact Voronoi) ; ratio %.4f (code) vs %.4f (exact) = 5/4 ; (6/4)(0.372/kappa_sq)^2 = %.4f"
    % (c0_sq_code, c0_hex_code, c0_hex_exact, c0_sq_code / c0_hex_code, c0_sq_code / c0_hex_exact, 1.5 * (KAPPA_HEX / KAPPA_SQ) ** 2))

log("== 4. is c(0) a realised 'saturated count'? ==")
d = np.load(os.path.join(HERE, "gauss_prime_angles_4000000.npz")); P, T = d["P"], d["T"]
tmin = float(np.min(np.minimum(T, 1 - T))); qmin = int(P[np.argmin(np.minimum(T, 1 - T))])
c_tmin = float(model_square(np.array([tmin]))[0])
# e = 1 term alone at tmin (no later terms contribute since used saturates): n_1
d1 = 2 * math.sin(math.pi * tmin / 4); n1 = (1 - math.exp(-R * R * d1 * d1 / KAPPA_SQ ** 2)) / (4 * d1 * d1)
log("  square: smallest cached ||theta4|| = %.6f at q = %d (sqrt(q) ||theta4|| = %.4f) ; model c = %.1f (e = 1 term n_1 = %.1f) ; pool cap %.1f ; disc cap %.1f"
    % (tmin, qmin, tmin * math.sqrt(qmin), c_tmin, n1, NWIN / 4, math.pi * R * R / 4))
log("  (resonance_analyse.log line 57 lists the same ceilings: pool cap 3660.2, exclusion model at h/n = 0: 5400.0 ; saturation_probe.log: observed e = 1 classes 2450 at theta4 = 0.0064 vs model 2196)")
out["theta_min"] = dict(theta=tmin, q=qmin, c_model=c_tmin, n1=n1, pool_cap=NWIN / 4)

log("== 5. the ratios ==")
rA = sq["abs_sum"] / hx["abs_sum"]; rS = sq["signed_sum"] / hx["signed_sum"]; rC = sq["c_at_0_model"] / hx["c_at_0_model"]
rhalf = (sq["c_at_0_model"] / 2) / (hx["c_at_0_model"] / 2)
out["ratios"] = dict(abs_sum=rA, signed_sum=rS, c_at_0=rC, abs_sum_vs_README=sq["abs_sum"] / 2147.0,
                     claim=dict(abs_ratio=2715.29 / 2147.0, sq_abs_over_signed=2715.29 / 2613.88, hex_abs_over_signed=2147.0 / 2077.0, neg_frac=50.7 / 2715.29))
log("  A_sq/A_hex = %.4f (claim 1.265 used README 2147: %.4f) ; S_sq/S_hex = %.4f ; c(0)_sq/c(0)_hex = %.4f (code kappas) ; exact-geometry 5/4 = 1.25"
    % (rA, sq["abs_sum"] / 2147.0, rS, rC))
log("  exact decomposition A = (c(0) - c_0)/2 + 2N:  square %.2f = (%.1f - %.2f)/2 + 2*%.2f ; hex %.2f = (%.2f - %.2f)/2 + 2*%.2f"
    % (sq["abs_sum"], sq["c_at_0_model"], sq["c0"], sq["neg_mass"], hx["abs_sum"], hx["c_at_0_model"], hx["c0"], hx["neg_mass"]))
log("  so A_sq/A_hex - c(0)_sq/c(0)_hex = %.4f: from c_0 (%.2f vs %.2f) and from 2N (%.1f vs %.1f); neither is 'decay'" % (rA - rC, sq["c0"], hx["c0"], 2 * sq["neg_mass"], 2 * hx["neg_mass"]))
log("  claim's quoted numbers: 2715.29/2613.88 = %.4f (3.9%%) ; 2147/2077.0 = %.4f (3.4%%) ; 50.7/2715.29 = %.4f (1.9%%)" % (2715.29 / 2613.88, 2147.0 / 2077.0, 50.7 / 2715.29))
log("  share of A from m <= 63: square %.1f%% hex %.1f%% ; m <= 200: square %.1f%% hex %.1f%%"
    % (100 * sq["abs_partial"][63] / sq["abs_sum"], 100 * hx["abs_partial"][63] / hx["abs_sum"], 100 * sq["abs_partial"][200] / sq["abs_sum"], 100 * hx["abs_partial"][200] / hx["abs_sum"]))

json.dump(out, open(os.path.join(HERE, "verify_resonance-cycles_3.json"), "w"), indent=1, default=float)
log("wrote verify_resonance-cycles_3.json (%.0f s)" % (time.time() - t0))
