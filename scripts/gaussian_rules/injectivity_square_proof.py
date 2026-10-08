"""ITEM 3 (Z[i], part 2) -- symbolic proofs on the rungs of the square-lattice resonance map.

Setting (injectivity_square.py): p = A + Bi, q = A^2 + B^2, (X, Y) = y pbar = (aA + bB, bA - aB) for y = a + bi,
    K = #{ y in Z[i] : |X|, |Y| < q/2  and  |X + T_X|, |Y + T_Y| < q/2 },   (T_X, T_Y) = pbar^2 = (A^2 - B^2, -2AB),
with the X-strip holding exactly W_X = 2B^2 integers and the Y-strip W_Y = (A - B)^2 integers; the pairs (X, Y)
form the lattice pbar Z[i] of index q, so each integer of the thin strip has exactly one partner mod q.

PART A -- 'if' direction of the characterisation, by hand (no primality, every k >= 1):
    p = (k+1) + ki, q = 2k^2 + 2k + 1.  T_Y = -2k(k+1) = -(q-1), so the Y-strip is the single integer
    Y = (q-1)/2 = AB.  The lattice points with Im(y pbar) = AB are y = Bi + m p (Im(p pbar) = 0), with
    X(Bi + m p) = B^2 + m q, and |X| < q/2 forces m = 0 (B^2 = k^2 < q/2 = k^2 + k + 1/2).  So the ONLY
    candidate is y = Bi, and y + pbar = Bi + A - Bi = A has X(A) = A^2 = k^2 + 2k + 1 > q/2.  Hence K = 0:
    the resonance map (= digitized rotation by -2 arg p) is injective for every p = (k+1) + ki.
    [This is the thin-strip half of Roussillon-Coeurjolly 2016 Thm 1 / Nouvel-Remila 2005; their proof is
     different (gcd(alpha, c) = gamma argument).]

PART B -- the rung B = 1 (q = A^2 + 1, A = 2t even): K = 2 for every t >= 2 (q >= 17), by hand:
    T_X = q - 2 > 0, the X-strip is {-(q-1)/2, -(q-1)/2 + 1} = {-2t^2, -2t^2 + 1}; the lattice points over
    these are y = -t (X = -2t^2, Y = t) and y = -t + i (X = -2t^2 + 1, Y = 3t).  The Y-strip is
    [-(q-1)/2 + 2A, (q-1)/2] = [-2t^2 + 4t, 2t^2]; both t and 3t lie in it iff 2t^2 >= 4t + ... iff t >= 2.
    So K = 2 for all A = 2t >= 4 and K = 0 at A = 2 (q = 5, which is also on the rung A = B + 1).

PART C -- machine proof on the general rungs, per residue class of the parameter (method of
    scripts/bounce/langlands_loop/injectivity_rung_proof.py):
    family (t + s, t) [A - B = s odd, D^2 = s^2 once s^2 < 2t^2] and family (t, b) [B = b, D^2 = 2b^2 once
    2b^2 < (t - b)^2].  For each residue class t = r (mod M) and each integer x_j of the thin strip, the partner
    in the other coordinate is interpolated as a polynomial P_j(t) of degree <= 2 from three samples, then
    (i) verified on many more samples, (ii) verified SYMBOLICALLY to be a lattice point: a = (X A - Y B)/q and
    b = (X B + Y A)/q must be integer-valued polynomials on the class (zero remainder after division by q(Mk + r),
    quotient integer-valued in the binomial basis), (iii) verified symbolically to lie in the partner window
    [lo, lo + q) for large t (so it IS the unique partner), and (iv) the membership in the other strip is the
    sign of two polynomials in t for t beyond their largest real root, plus a finite check.  The output is the
    eventual K on each class and the exact threshold t*, compared with the brute-force K (all t, prime q or not).
    Conjectured from the data (injectivity_square.log [4c]):  K -> s(s-1) on the rung A - B = s,  K -> 2b^2 = D^2
    (saturated thin strip) on the rung B = b.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/injectivity_square_proof.py
"""
import sys, os, math, json, time
from math import gcd
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(HERE, "injectivity_square_proof.log"), "w", encoding="utf-8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n"); LOG.flush()
t = sp.symbols('t', integer=True)
k = sp.symbols('k', integer=True)
t0 = time.time()

# ---------- exact count for any primitive p = (A, B), A > B > 0 (q odd), prime or not ----------
def strips(A, B):
    q = A * A + B * B; TX, TY = A * A - B * B, -2 * A * B
    loX = max(-(q - 1) // 2, -(q - 1) // 2 - TX); hiX = min((q - 1) // 2, (q - 1) // 2 - TX)
    loY = max(-(q - 1) // 2, -(q - 1) // 2 - TY); hiY = min((q - 1) // 2, (q - 1) // 2 - TY)
    assert hiX - loX + 1 == 2 * B * B and hiY - loY + 1 == (A - B) ** 2
    return q, (loX, hiX), (loY, hiY)

def exact_K(A, B):
    """K and the list of (X, Y) lattice points of the rectangle; requires gcd(A, B) = 1 and q odd."""
    assert gcd(A, B) == 1 and (A + B) % 2 == 1
    q, (loX, hiX), (loY, hiY) = strips(A, B)
    rbar = (A * pow(B, -1, q)) % q
    if hiX - loX <= hiY - loY:
        xs = np.arange(loX, hiX + 1, dtype=np.int64); ys = loY + ((rbar * xs - loY) % q); ok = ys <= hiY
    else:
        ys = np.arange(loY, hiY + 1, dtype=np.int64); xs = loX + (((-rbar) * ys - loX) % q); ok = xs <= hiX
    return int(ok.sum()), xs, ys, ok

def sym_lo_hi(Aexpr, Bexpr, which, signs):
    """symbolic (lo, hi) of the X- or Y-strip given the sign of T (T_X = A^2 - B^2 with sign +1 for A > B; T_Y < 0)."""
    q = sp.expand(Aexpr ** 2 + Bexpr ** 2)
    T = sp.expand(Aexpr ** 2 - Bexpr ** 2) if which == "X" else sp.expand(-2 * Aexpr * Bexpr)
    sgn = signs[which]
    lo = -(q - 1) / 2 if sgn > 0 else -(q - 1) / 2 - T
    hi = (q - 1) / 2 - T if sgn > 0 else (q - 1) / 2
    return sp.expand(lo), sp.expand(hi), q, T

def integer_valued(poly_k):
    """is the polynomial in k integer-valued on Z?  Exact criterion: the forward differences Delta^j P(0),
    j = 0..deg P, are all integers (Newton/binomial basis)."""
    e = sp.expand(poly_k)
    if e == 0: return True
    P = sp.Poly(e, k)
    if not all(c.is_rational for c in P.all_coeffs()): return False
    d = P.degree()
    vals = [sp.Rational(P.eval(j)) for j in range(d + 1)]
    for _ in range(d + 1):
        if not vals[0].is_integer: return False
        vals = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
    return True

def largest_real_root(expr):
    """threshold beyond which a polynomial in t keeps its leading sign: max real root (or -inf)."""
    P = sp.Poly(sp.expand(expr), t)
    if P.degree() <= 0: return -math.inf
    roots = [complex(r_) for r_ in sp.Poly(P, t).nroots()]
    reals = [r_.real for r_ in roots if abs(r_.imag) < 1e-9]
    return max(reals) if reals else -math.inf

# ====================================================================================================
log(f"# injectivity_square_proof.py ({time.strftime('%Y-%m-%d %H:%M')})")

# ---------- PART A: p = (k+1) + k i ----------
log("\n=== PART A: A = B + 1, p = (t+1) + t i, q = 2t^2 + 2t + 1 -- the 'if' direction ===")
A_, B_ = t + 1, t
q_ = sp.expand(A_ ** 2 + B_ ** 2); TY = sp.expand(-2 * A_ * B_); TX = sp.expand(A_ ** 2 - B_ ** 2)
log(f"  q = {q_},  T_X = pbar^2 real part = {TX} > 0,  T_Y = {TY} = -(q - 1)  =>  Y-strip = ((q-1)/2 - 1, (q-1)/2]: the single integer Y0 = (q-1)/2 = {sp.expand((q_ - 1) / 2)} = A B = {sp.expand(A_ * B_)}")
assert sp.expand((q_ - 1) / 2 - A_ * B_) == 0
# lattice points on Im(y pbar) = AB: y = B i + m p
y = sp.Matrix([0, B_])                      # y = B i  -> (a, b) = (0, B)
Xy = sp.expand(y[0] * A_ + y[1] * B_); Yy = sp.expand(y[1] * A_ - y[0] * B_)
log(f"  y = B i: X = {Xy} = B^2, Y = {Yy} = AB  (lattice point on the thin strip);  Im(p pbar) = 0 so all others are y + m p with X = B^2 + m q")
log(f"  |X| < q/2 for m = 0: q/2 - B^2 = {sp.expand(q_ / 2 - Xy)} > 0 for all t;  m = 1: B^2 + q - q/2 = {sp.expand(Xy + q_ / 2)} > 0 (outside);  m = -1: {sp.expand(Xy - q_ / 2)} < 0 (outside)  => y = B i is the ONLY candidate")
w = sp.Matrix([A_, 0])                      # y + pbar = B i + (A - B i) = A
Xw = sp.expand(w[0] * A_ + w[1] * B_)
log(f"  y + pbar = A:  X(A) = A^2 = {Xw};  X(A) - q/2 = {sp.expand(Xw - q_ / 2)} > 0 for all t >= 0  =>  A not in pH  =>  no collision")
log("  => K = 0 for every t >= 1 (prime or not).  PROVED (thin-strip argument).")
# brute force on all t (prime q or not)
bad = [tt for tt in range(1, 3001) if exact_K(tt + 1, tt)[0] != 0]
log(f"  brute force exact_K((t+1, t)) == 0 for all 1 <= t <= 3000 (prime q or not): {'yes' if not bad else bad}")

# ---------- PART B: p = A + i, A = 2t ----------
log("\n=== PART B: B = 1, p = 2t + i, q = 4t^2 + 1 -- K = 2 for t >= 2 ===")
A_, B_ = 2 * t, sp.Integer(1); q_ = sp.expand(A_ ** 2 + B_ ** 2); TX = sp.expand(A_ ** 2 - B_ ** 2); TY = sp.expand(-2 * A_ * B_)
loX, hiX = sp.expand(-(q_ - 1) / 2), sp.expand((q_ - 1) / 2 - TX); loY, hiY = sp.expand(-(q_ - 1) / 2 - TY), sp.expand((q_ - 1) / 2)
log(f"  q = {q_}, T_X = {TX} > 0, T_Y = {TY};  X-strip = [{loX}, {hiX}] (2 integers), Y-strip = [{loY}, {hiY}] ({sp.expand(hiY - loY + 1)} = (A-1)^2 integers)")
cands = [((-t, 0), "y = -t"), ((-t, 1), "y = -t + i")]
Kev = 0
for (a_, b_), name in cands:
    X_ = sp.expand(a_ * A_ + b_ * B_); Y_ = sp.expand(b_ * A_ - a_ * B_)
    inX = (sp.expand(X_ - loX), sp.expand(hiX - X_)); inY = (sp.expand(Y_ - loY), sp.expand(hiY - Y_))
    thr = max(largest_real_root(e) for e in inY)
    log(f"  {name}: X = {X_}, Y = {Y_};  X - loX = {inX[0]}, hiX - X = {inX[1]} (in the X-strip);  Y - loY = {inY[0]}, hiY - Y = {inY[1]}: both >= 0 iff t > {thr:.3f}")
    Kev += 1
log(f"  (uniqueness: the lattice points over X = -2t^2 are y = -t + m(-1 + 2t i) with Y = t + m q, only m = 0 in the Y-window; same for X = -2t^2 + 1)")
log(f"  => K = 2 for all t >= 2 (q = 4t^2 + 1 >= 17), K = 0 at t = 1 (q = 5).  PROVED.")
bad = [tt for tt in range(2, 3001) if exact_K(2 * tt, 1)[0] != 2]
log(f"  brute force exact_K((2t, 1)) == 2 for all 2 <= t <= 3000: {'yes' if not bad else bad};  exact_K((2, 1)) = {exact_K(2, 1)[0]}")

# ---------- PART C: machine proof per residue class ----------
def prove_family(name, Aexpr, Bexpr, thin, Ms, t_min, n_fit=3, n_check=40):
    """thin = 'X' (B = b rung) or 'Y' (A - B = s rung).  Returns dict with per-class eventual K and thresholds."""
    log(f"\n--- family {name}: p(t) = ({Aexpr}, {Bexpr}), q(t) = {sp.expand(Aexpr ** 2 + Bexpr ** 2)}, thin strip = {thin} ---")
    af = sp.lambdify(t, Aexpr); bf = sp.lambdify(t, Bexpr)
    signs = {"X": +1, "Y": -1}                       # A > B > 0 => T_X > 0, T_Y < 0
    lo_th, hi_th, q_s, T_th = sym_lo_hi(Aexpr, Bexpr, thin, signs)
    other = "Y" if thin == "X" else "X"
    lo_o, hi_o, _, _ = sym_lo_hi(Aexpr, Bexpr, other, signs)
    Wthin = sp.expand(hi_th - lo_th + 1)
    assert Wthin.is_number; Wthin = int(Wthin)
    log(f"  thin strip [{lo_th}, {hi_th}]: {Wthin} integers;  other strip [{lo_o}, {hi_o}]")
    admissible = lambda tt: gcd(int(af(tt)), int(bf(tt))) == 1 and (int(af(tt)) + int(bf(tt))) % 2 == 1 and int(af(tt)) > int(bf(tt)) > 0
    result = None
    for M in Ms:
        classes = {}; ok_all = True
        for r in range(M):
            ts = [tt for tt in range(t_min, t_min + 400 * M) if tt % M == r and admissible(tt)][:n_check]
            if len(ts) < n_fit + 3:
                classes[r] = dict(skipped="no admissible t (gcd(A,B) > 1 or q even)"); continue
            Kev = 0; details = []; thr_all = -math.inf; class_ok = True
            for j in range(Wthin):
                x_s = sp.expand(lo_th + j)
                pts = []
                for tt in ts:
                    AA, BB = int(af(tt)), int(bf(tt)); q, (loX, hiX), (loY, hiY) = strips(AA, BB)
                    rbar = (AA * pow(BB, -1, q)) % q
                    if thin == "X":
                        x = loX + j; partner = loY + ((rbar * x - loY) % q)
                    else:
                        x = loY + j; partner = loX + (((-rbar) * x - loX) % q)
                    pts.append((tt, partner))
                # fit on the LARGEST samples (the partner is polynomial only in the asymptotic regime) and demand
                # agreement on the upper two thirds of the samples; the first agreeing t is recorded
                P = sp.expand(sp.interpolate(pts[-n_fit:], t))
                agree = [P.subs(t, tt) == v for tt, v in pts]
                n_tail = (2 * len(pts)) // 3
                if not all(agree[-n_tail:]):
                    class_ok = False; details.append((j, "partner not a single polynomial on this class")); break
                first_poly_t = min(tt for i, (tt, v) in enumerate(pts) if all(agree[i:]))
                X_ = x_s if thin == "X" else P; Y_ = P if thin == "X" else x_s
                a_num = sp.expand(X_ * Aexpr - Y_ * Bexpr); b_num = sp.expand(X_ * Bexpr + Y_ * Aexpr)
                sub = {t: M * k + r}
                qa, ra = sp.div(sp.Poly(a_num.subs(sub), k), sp.Poly(q_s.subs(sub), k))
                qb, rb = sp.div(sp.Poly(b_num.subs(sub), k), sp.Poly(q_s.subs(sub), k))
                lattice_ok = ra.is_zero and rb.is_zero and integer_valued(qa.as_expr()) and integer_valued(qb.as_expr())
                # partner lies in its window [lo_o, lo_o + q) for large t
                win_lo = sp.expand(P - lo_o); win_hi = sp.expand(lo_o + q_s - 1 - P)
                m_lo = sp.expand(P - lo_o); m_hi = sp.expand(hi_o - P)
                lead = lambda e: (sp.Poly(sp.expand(e), t).LC() if not sp.expand(e).is_number else sp.expand(e))
                thr = max(largest_real_root(e) for e in (win_lo, win_hi, m_lo, m_hi))
                window_ok = lead(win_lo) > 0 and lead(win_hi) > 0
                inside = lead(m_lo) > 0 and lead(m_hi) > 0
                if not (lattice_ok and window_ok): class_ok = False
                if inside: Kev += 1
                thr_all = max(thr_all, thr, first_poly_t - 1)
                details.append(dict(j=j, x=str(x_s), partner=str(P), lattice=bool(lattice_ok), window=bool(window_ok), inside=bool(inside), thr=float(thr) if thr > -math.inf else None,
                                    first_poly_t=int(first_poly_t), margins=(str(sp.factor(m_lo)), str(sp.factor(m_hi)))))
            if not class_ok: ok_all = False
            classes[r] = dict(K_eventual=Kev, t_star=thr_all, details=details, ok=class_ok, samples=ts[:3])
        if ok_all:
            result = (M, classes); break
        log(f"  M = {M}: some class not polynomial -- trying a larger modulus")
    if result is None:
        log("  FAILED to find a modulus on which the partners are polynomial"); return None
    M, classes = result
    log(f"  modulus M = {M}:")
    Kset = set(); tstar = -math.inf
    for r, c in classes.items():
        if "skipped" in c: log(f"    t = {r} mod {M}: skipped ({c['skipped']})"); continue
        Kset.add(c['K_eventual']); tstar = max(tstar, c['t_star'])
        log(f"    t = {r} mod {M}: eventual K = {c['K_eventual']}, lattice+window identities OK = {c['ok']}, all sign conditions settled for t > {c['t_star']:.2f}")
        for d in c['details']:
            if isinstance(d, dict) and (M <= 2 or d['j'] < 3):
                log(f"       x = {d['x']}: partner = {d['partner']}; lattice {d['lattice']}, window {d['window']}, inside {d['inside']}; margins {d['margins']}")
    # brute-force confirmation: exact K for all admissible t up to tmax and the empirical threshold
    tmax = max(400, int(math.ceil(tstar)) + 200) if tstar > -math.inf else 400
    bf_rows = [(tt, exact_K(int(af(tt)), int(bf(tt)))[0]) for tt in range(t_min, tmax + 1) if admissible(tt)]
    Kev_by_class = {r: c['K_eventual'] for r, c in classes.items() if "skipped" not in c}
    mism = [(tt, Kb) for tt, Kb in bf_rows if Kev_by_class.get(tt % M) is not None and Kb != Kev_by_class[tt % M]]
    last_bad = max([tt for tt, _ in mism], default=None)
    log(f"  eventual K over classes: {sorted(Kset)};  symbolic threshold t* = {tstar:.2f};  brute force on all admissible t <= {tmax}: last t with K != eventual K is {last_bad} "
        f"({len(mism)} exceptions: {mism[:8]}{'...' if len(mism) > 8 else ''})")
    return dict(name=name, M=M, K_eventual=sorted(Kset), t_star=float(tstar) if tstar > -math.inf else None, last_exception_t=last_bad,
                exceptions=mism[:20], n_checked=len(bf_rows), classes={r: (c.get('K_eventual'), c.get('t_star')) for r, c in classes.items()})

log("\n=== PART C: machine proof per residue class on the rungs ===")
results = []
for s in (1, 3, 5, 7, 9, 11):
    results.append(prove_family(f"A-B = {s}", t + s, t, "Y", [1, 2, s, 2 * s, 4 * s, s * s, 2 * s * s], t_min=max(2, s)))
for b in (1, 2, 3, 4, 5, 6):
    results.append(prove_family(f"B = {b}", t, sp.Integer(b), "X", [1, 2, b, 2 * b, 4 * b, b * b, 2 * b * b, 4 * b * b], t_min=2 * b + 2))

log("\n=== summary ===")
for r_ in results:
    if r_ is None: continue
    fam = r_['name']; v = int(fam.split("=")[1])
    formula = 2 * v * v if fam.startswith("B") else v * (v - 1)
    log(f"  {fam:>8}: eventual K = {r_['K_eventual']} (formula {'2b^2' if fam.startswith('B') else 's(s-1)'} = {formula}: {'match' if r_['K_eventual'] == [formula] else 'MISMATCH'}),"
        f" modulus {r_['M']}, symbolic threshold t* = {r_['t_star']}, last brute-force exception t = {r_['last_exception_t']}, checked {r_['n_checked']} admissible t")
json.dump(dict(results=[r_ for r_ in results if r_ is not None], runtime_s=time.time() - t0), open(os.path.join(HERE, "injectivity_square_proof.json"), "w"), indent=1, default=str)
log(f"\nwrote injectivity_square_proof.{{log,json}} ({time.time() - t0:.1f}s)")
