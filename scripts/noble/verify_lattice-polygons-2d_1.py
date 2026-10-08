"""Independent verification of the 'lattice-polygons-2d' winding / selection-rule claim (noble study, verifier pass 1).

CLAIM under test (from the build agent):
  For the resonance map g(z) = round(rho z), rho = pbar/p (then strip factors of p), on Z[i] and Z[w], the cycle
  polygon (vertices = coprime points in orbit order) has winding number about its centroid
      w = round(e theta'),   theta' = arg(rho)/2pi in (-1/2, 1/2]   (signed rotation per step),
  NOT round(e theta4) with theta4 = {4 theta}; and if the holonomy is h = exp(2 pi i m / ord h) (z_{e_q} = h z_0),
  every nonzero Fourier mode Z_k has k = m (mod ord h), so w = m (mod ord h) and the centroid is 0 for h != 1.

This script re-implements everything from scratch (no import of gauss.py / explore.py / polygeom.py):
  * exact integer nearest-point rounding (square lattice: per coordinate; hex lattice: exact norm comparison over a
    3x3 block of candidates, ties detected), p-stripping, cycle sweep from the window |a|,|b| <= R;
  * own DFT fit, own winding (sum of signed angle increments about the centroid), own holonomy / e_q;
  * selection rule tested on ALL modes (not only the dominant one);
  * extensions beyond the build agent's census: more primes and a larger window, to see whether
    w = round(e theta') is a theorem-like regularity or a census artefact.
Outputs: verify_lattice-polygons-2d_1.log / .json (this directory).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/verify_lattice-polygons-2d_1.py
"""
from __future__ import annotations
import os, sys, json, math, cmath, time
from collections import Counter
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, "verify_lattice-polygons-2d_1.log"); JS = os.path.join(HERE, "verify_lattice-polygons-2d_1.json")
_logf = open(LOG, "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); _logf.write(s + "\n"); _logf.flush()

SQ3 = math.sqrt(3.0)

# ------------------------------------------------------------------ lattices
class Gauss:
    name = "Z[i]"
    units = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    unit_turn = {(1, 0): (0, 1), (0, 1): (1, 4), (-1, 0): (1, 2), (0, -1): (3, 4)}   # h = exp(2 pi i a/b): (a, b) with b = ord h
    @staticmethod
    def mul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
    @staticmethod
    def conj(z): return (z[0], -z[1])
    @staticmethod
    def norm(z): return z[0] * z[0] + z[1] * z[1]
    @staticmethod
    def cx(z): return complex(z[0], z[1])
    @staticmethod
    def round_div(X, q):
        """nearest point of Z[i] to (X0 + X1 i)/q, q odd: per-coordinate rounding, never a tie."""
        return ((2 * X[0] + q) // (2 * q), (2 * X[1] + q) // (2 * q)), False
    @staticmethod
    def primes(lo, hi):
        out = []
        for q in range(lo, hi + 1):
            if q % 4 != 1 or any(q % d == 0 for d in range(2, int(q ** .5) + 1)): continue
            for A in range(1, int(q ** .5) + 1):
                B2 = q - A * A; B = int(round(B2 ** .5))
                if B * B == B2 and A > B > 0: out.append((q, (A, B))); break
        return out

class Eis:
    name = "Z[w]"
    # (a, b) = a + b w, w = e^{2 pi i/3};  w^2 = -1 - w
    units = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]          # 1, w, w^2, -1, -w, -w^2
    unit_turn = {(1, 0): (0, 1), (0, 1): (1, 3), (-1, -1): (2, 3), (-1, 0): (1, 2), (0, -1): (5, 6), (1, 1): (1, 6)}
    @staticmethod
    def mul(x, y):
        a, b = x; c, d = y
        return (a * c - b * d, a * d + b * c - b * d)
    @staticmethod
    def conj(z): return (z[0] - z[1], -z[1])
    @staticmethod
    def norm(z): return z[0] * z[0] - z[0] * z[1] + z[1] * z[1]
    @staticmethod
    def cx(z): return complex(z[0] - 0.5 * z[1], SQ3 / 2 * z[1])
    @staticmethod
    def round_div(X, q):
        """nearest point of Z[w] to (X0 + X1 w)/q by exact norm comparison over a 3x3 candidate block; tie flag."""
        a0, b0 = X[0] // q, X[1] // q
        best = None; tie = False
        for da in (-1, 0, 1, 2):
            for db in (-1, 0, 1, 2):
                a, b = a0 + da, b0 + db; r = (X[0] - q * a, X[1] - q * b)
                n = r[0] * r[0] - r[0] * r[1] + r[1] * r[1]
                if best is None or n < best[0]: best = (n, (a, b)); tie = False
                elif n == best[0]: tie = True
        return best[1], tie
    @staticmethod
    def primes(lo, hi):
        """(q, p) for split primes q = 1 mod 3, p = c + d w with arg p in (0, 30 deg) (same convention as hex_polygons.py)."""
        out = []
        for q in range(lo, hi + 1):
            if q % 3 != 1 or any(q % d == 0 for d in range(2, int(q ** .5) + 1)): continue
            found = None
            for c in range(-2 * int(q ** .5) - 2, 2 * int(q ** .5) + 3):
                for d in range(-2 * int(q ** .5) - 2, 2 * int(q ** .5) + 3):
                    if c * c - c * d + d * d == q:
                        ang = math.degrees(cmath.phase(Eis.cx((c, d))))
                        if 0 < ang < 30: found = (c, d)
            out.append((q, found))
        return out

# ------------------------------------------------------------------ the map and the sweep
def make_g(L, p):
    q = L.norm(p); pb = L.conj(p); pb2 = L.mul(pb, pb)
    ties = [0]; strips = Counter()
    def divisible(z):
        t = L.mul(z, pb); return t[0] % q == 0 and t[1] % q == 0
    def strip(z):
        k = 0
        while divisible(z):
            t = L.mul(z, pb); z = (t[0] // q, t[1] // q); k += 1
        return z, k
    def g(z):
        w, tie = L.round_div(L.mul(pb2, z), q)
        ties[0] += tie
        w, k = strip(w); strips[k] += 1
        return w
    return g, strip, ties, strips

def sweep(L, p, R, maxlen=200000):
    g, strip, ties, strips = make_g(L, p)
    fate = {}; cycles = {}; ndiv = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if (a, b) == (0, 0): continue
            z, _ = strip((a, b))
            path = []; seen = {}; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen:
                    cyc = path[seen[z]:]; j = cyc.index(min(cyc)); key = tuple(cyc[j:] + cyc[:j])
                    res = cycles.setdefault(key, len(cycles)); break
                if len(path) > maxlen: res = "div"; ndiv += 1; break
                seen[z] = len(path); path.append(z); z = g(z)
            for x in path: fate[x] = res
    # strip statistics ON cycles only
    cyc_strips = Counter()
    for key in cycles:
        for z in key:
            w, tie = L.round_div(L.mul(L.mul(L.conj(p), L.conj(p)), z), L.norm(p)); _, k = strip(w); cyc_strips[k] += 1
    return list(cycles.keys()), ndiv, ties[0], cyc_strips

def unit_of(L, z0, z):
    for u in L.units:
        if L.mul(u, z0) == z: return u
    return None

def analyse(L, p, V):
    q = L.norm(p); rho = L.cx(L.conj(p)) / L.cx(p); thp = cmath.phase(rho) / (2 * math.pi)     # theta' in (-1/2, 1/2]
    nU = len(L.units); thU = (nU * thp) % 1.0; thUp = thU - 1 if thU > 0.5 else thU                 # theta4 (or theta6), folded
    e = len(V); zs = np.array([L.cx(z) for z in V])
    # holonomy
    eq = h = None
    for j in range(1, e + 1):
        u = unit_of(L, V[0], V[j % e])
        if u is not None: eq, h = j, u; break
    mnum, oh = L.unit_turn[h]
    Z = np.fft.fft(zs) / e; amps = np.abs(Z); scale = max(amps.max(), 1e-300)
    if e == 1:
        return dict(e=1, eq=eq, oh=oh, w_geo=0, w_fit=0, w_pred=int(round(thp)), w_pred_U=int(round(thUp)), sel_max_rel=0.0,
                    centre_abs=0.0, h1=(oh == 1), wgeo_err=0.0, margin=None)
    a = amps.copy(); a[0] = -1; k = int(np.argmax(a)); w_fit = k if 2 * k <= e else k - e
    c = Z[0]; v = zs - c
    if np.any(np.abs(v) < 1e-12): wg = None; err = None
    else:
        tot = float(np.sum(np.angle(np.roll(v, -1) / v))) / (2 * math.pi); wg = int(round(tot)); err = abs(tot - wg)
    ks = np.arange(e); bad = ((ks - mnum) % oh) != 0
    sel = float(amps[bad].max() / scale) if bad.any() else 0.0
    # dominance margin: |Z_k*| vs sum of all other nonzero modes (diagnostic only: > 1 means the k* mode dominates the rest in l1)
    other = float(np.sum(amps) - amps[0] - amps[k])
    return dict(e=e, eq=eq, oh=oh, w_geo=wg, w_fit=w_fit, w_pred=int(round(e * thp)), w_pred_U=int(round(e * thUp)),
                sel_max_rel=sel, centre_abs=float(abs(c)), h1=(oh == 1), wgeo_err=err, margin=float(amps[k] / other) if other > 0 else float("inf"),
                dist=abs(e * thp - round(e * thp)), radius=float(amps[k]), minnorm=min(L.norm(z) for z in V))

def run(L, plist, R, label):
    T = time.time(); tot = Counter(); fails = []; per = []; strips_all = Counter(); ties_all = 0; ndiv_all = 0
    margins = []; dists = []
    for q, p in plist:
        cycs, ndiv, ties, cs = sweep(L, p, R)
        ties_all += ties; ndiv_all += ndiv; strips_all.update(cs)
        n = 0
        for V in cycs:
            r = analyse(L, p, list(V)); n += 1
            tot["cycles"] += 1
            tot["e==1"] += (r["e"] == 1)
            tot["w_geo==w_fit"] += (r["w_geo"] == r["w_fit"])
            tot["w_geo==round(e theta')"] += (r["w_geo"] == r["w_pred"])
            tot["w_geo==round(e thetaU')"] += (r["w_geo"] == r["w_pred_U"])
            tot["w_geo==round(e thetaU') & e>1"] += (r["w_geo"] == r["w_pred_U"] and r["e"] > 1)
            tot["selection rule (all modes, rel 1e-9)"] += (r["sel_max_rel"] < 1e-9)
            tot["h!=1"] += (not r["h1"])
            tot["centre==0 among h!=1 (abs<1e-9)"] += ((not r["h1"]) and r["centre_abs"] < 1e-9)
            if r["e"] > 1 and r["margin"] is not None:
                margins.append(r["margin"]); tot["dominance margin > 1 (diagnostic)"] += (r["margin"] > 1)
                # rigorous a-posteriori certificate that winding(about centroid) = w_fit:
                # v_j = A omega^{k j} + r_j, |r_j| <= S = sum of the other nonzero |Z_m|; if S < |A| each vertex angle is within
                # d = arcsin(S/|A|) of the main mode, and if 2 pi |w|/e + 2 d < pi every principal increment equals 2 pi w/e + d_{j+1} - d_j,
                # so the increments telescope to 2 pi w exactly.
                M = r["margin"]; d = math.asin(min(1.0, 1.0 / M)) if M > 0 else math.pi / 2
                tot["winding = w_fit CERTIFIED (dominance)"] += (M > 1 and 2 * math.pi * abs(r["w_fit"]) / r["e"] + 2 * d < math.pi)
                tot["gcd(e, w) > 1 (multiply-covered star)"] += (math.gcd(r["e"], abs(r["w_fit"])) > 1)
                dists.append(r["dist"])
            if r["w_geo"] != r["w_pred"] or r["sel_max_rel"] >= 1e-9 or (not r["h1"] and r["centre_abs"] >= 1e-9):
                fails.append(dict(q=q, p=list(p), **{k: v for k, v in r.items()}))
        per.append((q, n))
    log("  [%s] %s, R = %d, %d primes (q in [%d, %d]); %d cycles; divergent starts %d; rounding ties %d; strips per step on cycles %s  (%.1f s)"
        % (label, L.name, R, len(plist), plist[0][0], plist[-1][0], tot["cycles"], ndiv_all, ties_all, dict(strips_all), time.time() - T))
    for k, v in tot.items(): log("      %-44s %d" % (k, v))
    if margins:
        mg = np.array(margins); log("      dominance margin |Z_k*| / sum_{other k != 0} |Z_k|: min %.3f, median %.3f; cycles with margin <= 1: %d of %d"
                                     % (mg.min(), np.median(mg), int(np.sum(mg <= 1)), len(mg)))
    if dists:
        dd = np.array(dists); log("      ||e theta'|| over e > 1 cycles: max %.4f; cycles with ||e theta'|| > 0.4: %d, > 0.45: %d (near-ties of the rounding)"
                                   % (dd.max(), int(np.sum(dd > 0.4)), int(np.sum(dd > 0.45))))
    log("      failures (w_geo != round(e theta') or selection or centre): %d" % len(fails))
    for f in fails[:12]:
        log("        %s" % {k: f[k] for k in ("q", "p", "e", "eq", "oh", "w_geo", "w_fit", "w_pred", "dist", "radius", "minnorm", "margin", "sel_max_rel", "centre_abs")})
    return dict(label=label, lattice=L.name, R=R, primes=[q for q, _ in plist], totals=dict(tot), n_fail=len(fails), fails=fails[:50],
                ties=ties_all, div=ndiv_all, strips=dict(strips_all), margin_min=(float(min(margins)) if margins else None),
                n_margin_le1=int(sum(1 for m in margins if m <= 1)))

def main():
    T0 = time.time(); out = {}
    log("Verification of the lattice-polygons-2d winding claim (independent re-implementation)")
    # 0. the algebraic identities, symbolically
    log("\n0. algebra: with Z_k = (1/e) sum_j z_j omega^{-kj}, the DFT of z_{j+1} is omega^k Z_k, so E_k = (omega^k - rho) Z_k holds for ANY")
    log("   periodic sequence (eps_j := z_{j+1} - rho z_j); its numerical check (1e-13) only checks FFT conventions, not the dynamics.")
    log("   If z_{j+e_q} = h z_j then omega^{k e_q} Z_k = h Z_k, so Z_k = 0 unless h = exp(2 pi i k e_q / e) = exp(2 pi i k / ord h):")
    log("   k = m (mod ord h).  k = 0 is allowed only if m = 0, i.e. h = 1, so the centroid is 0 whenever h != 1.  (proof, 2 lines)")
    gp = Gauss.primes(5, 900)
    log("\n1. Z[i] census, same window as the build (R = 60, split q <= 900): %d primes" % len(gp))
    out["gauss_census"] = run(Gauss, gp, 60, "census")
    log("\n2. Z[i] extension: split q in (900, 1400], R = 60")
    out["gauss_ext_primes"] = run(Gauss, Gauss.primes(901, 1400), 60, "ext-primes")
    log("\n3. Z[i] extension: larger window R = 140 on q in {5, 13, 17, 29, 41, 241}")
    out["gauss_ext_window"] = run(Gauss, [t for t in gp if t[0] in (5, 13, 17, 29, 41, 241)], 140, "ext-window")
    hp_named = [(7, (3, 1)), (13, (4, 1)), (19, (5, 2)), (31, (6, 1)), (61, (9, 4)), (67, (9, 2))]
    ep = Eis.primes(7, 67)
    log("\n4. Z[w] census as the build (R = 60, p7 p13 p19 p31 p61 p67); arg-convention primes found: %s" % ep)
    out["eis_census"] = run(Eis, hp_named, 60, "census")
    log("\n5. Z[w] extension: all split q in (67, 500] with arg p in (0, 30 deg), R = 60")
    out["eis_ext"] = run(Eis, Eis.primes(68, 500), 60, "ext-primes")
    with open(JS, "w", encoding="utf-8") as f: json.dump(out, f, indent=1, default=float)
    log("\nwrote %s, %s (%.1f s)" % (LOG, JS, time.time() - T0))

if __name__ == "__main__":
    main()
