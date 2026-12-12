"""Review checks B/C: the pair chain simulated with exact integers (own code).
plain_walk  : the note's four rules, step by step (reference implementation).
block_walk  : the same chain, same coin stream, but c is updated in blocks (table of 6-step affine maps on the low bits).
              Validated against plain_walk walk by walk (identical merge step and identical final (d, c))."""
import random, math, sys, time, json
import numpy as np
from multiprocessing import Pool

TH = math.log2(3.0)
MU = 1.0 / (1.0 - TH / 2.0)
KBITS = 232
MASK = (1 << KBITS) - 1
SH_FLUSH = 144
VM = [(1 << (KBITS - s)) - 1 for s in range(0, 200)]
P3 = [1]
P3L = [1]

def ext(k):
    while len(P3) <= k:
        P3.append(P3[-1] * 3)
    while len(P3L) <= k:
        P3L.append((P3L[-1] * 3) & MASK)

ext(320)

def plain_walk(d, c, J, rnd):
    grb = rnd.getrandbits
    buf = 0; nb = 0
    ext(d + 8)
    for j in range(1, J + 1):
        if nb == 0:
            buf = grb(60); nb = 60
        p = buf & 1; buf >>= 1; nb -= 1
        if c & 1 == 0:
            if p:
                c = (3 * c + 1 - P3[d]) >> 1
            else:
                c >>= 1
        else:
            if p == 0:
                d += 1
                if d >= len(P3):
                    ext(d + 8)
                c = (3 * c + 1) >> 1
            elif d >= 1:
                d -= 1
                c = (c - P3[d]) >> 1
            else:
                d = 1
                c = (1 - 3 * c) >> 1
        if d == 0 and c == 0:
            return j, 0, 0
    return 0, d, c

def make_table():
    tab = [None] * (64 * 16 * 64)
    for dm in range(16):
        for cres in range(64):
            for co in range(64):
                c = cres; A = 1; bs = 0; G = 0; dd = 0
                for i in range(6):
                    p = (co >> i) & 1
                    if c & 1 == 0:
                        if p:
                            q = pow(3, (dm + dd) % 16, 64)
                            c = (3 * c + 1 - q) >> 1
                            A *= 3; bs = 3 * bs + (1 << i); G = 3 * G - (3 ** (dd + 6)) * (1 << i)
                        else:
                            c >>= 1
                    else:
                        if p == 0:
                            c = (3 * c + 1) >> 1
                            A *= 3; bs = 3 * bs + (1 << i); G = 3 * G
                            dd += 1
                        else:
                            q = pow(3, (dm + dd - 1) % 16, 64)
                            c = (c - q) >> 1
                            G = G - (3 ** (dd - 1 + 6)) * (1 << i)
                            dd -= 1
                    c &= 63
                tab[cres | (dm << 6) | (co << 10)] = (dd, A, bs, G)
    return tab

TAB = make_table()

def block_walk(d, c, J, rnd):
    grb = rnd.getrandbits
    buf = 0; nb = 0
    j = 0
    ext(d + 8)
    tab = TAB
    while True:
        cl = c & MASK
        At = 1; Bs = 0; Bg = 0; sh = 0
        E = d - 156
        if E < 0:
            E = 0
        while sh < SH_FLUSH and j < J:
            if d >= 6 and j + 6 <= J:
                if nb < 6:
                    buf |= grb(60) << nb; nb += 60
                co = buf & 63; buf >>= 6; nb -= 6
                dd, A, bs, G = tab[(cl & 63) | ((d & 15) << 6) | (co << 10)]
                e = d - 6
                cl = ((A * cl + bs + G * P3L[e]) >> 6) & MASK
                At *= A; Bs = A * Bs + (bs << sh); Bg = A * Bg + ((G * P3[e - E]) << sh)
                sh += 6; j += 6
                d += dd
                if d + 8 >= len(P3L):
                    ext(d + 8)
            else:
                if nb == 0:
                    buf = grb(60); nb = 60
                p = buf & 1; buf >>= 1; nb -= 1
                if cl & 1 == 0:
                    if p:
                        t = 1 - P3[d]
                        cl = ((3 * cl + t) >> 1) & MASK
                        At *= 3; Bs = 3 * Bs + (t << sh); Bg *= 3
                    else:
                        cl >>= 1
                else:
                    if p == 0:
                        cl = ((3 * cl + 1) >> 1) & MASK
                        At *= 3; Bs = 3 * Bs + (1 << sh); Bg *= 3
                        d += 1
                        if d + 8 >= len(P3L):
                            ext(d + 8)
                    elif d >= 1:
                        d -= 1
                        t = P3[d]
                        cl = ((cl - t) >> 1) & MASK
                        Bs -= t << sh
                    else:
                        d = 1
                        cl = ((1 - 3 * cl) >> 1) & MASK
                        At *= -3; Bs = (1 << sh) - 3 * Bs; Bg *= -3
                sh += 1; j += 1
            if d == 0 and (cl & VM[sh]) == 0:
                break
        num = At * c + Bs + Bg * P3[E]
        if num & ((1 << sh) - 1):
            raise AssertionError("block update is not an exact division")
        c = num >> sh
        if d == 0 and c == 0:
            return j, 0, 0
        if j >= J:
            return 0, d, c

def enum_counts(d0, c0, depth_max):
    """Exact enumeration of the (un-normalised) chain over all parity words: first-absorption counts."""
    first = [0] * (depth_max + 1)
    stack = [(d0, c0, 0)]
    ext(d0 + depth_max + 8)
    while stack:
        d, c, dep = stack.pop()
        for p in (0, 1):
            if c & 1 == 0:
                if p:
                    d2, c2 = d, (3 * c + 1 - P3[d]) >> 1
                else:
                    d2, c2 = d, c >> 1
            else:
                if p == 0:
                    d2, c2 = d + 1, (3 * c + 1) >> 1
                elif d >= 1:
                    d2, c2 = d - 1, (c - P3[d - 1]) >> 1
                else:
                    d2, c2 = 1, (1 - 3 * c) >> 1
            if d2 == 0 and c2 == 0:
                first[dep + 1] += 1
            elif dep + 1 < depth_max:
                stack.append((d2, c2, dep + 1))
    return first[1:]

def job(args):
    kind = args[0]
    if kind in ("plain", "block"):
        _, a, J, n, seed = args
        rnd = random.Random(seed)
        f = plain_walk if kind == "plain" else block_walk
        out = np.zeros(n, np.int32)
        for w in range(n):
            out[w] = f(a, 0, J, rnd)[0]
        return (kind, a, J), out
    if kind == "long":
        _, a, J, nmax, seed, tbudget = args
        rnd = random.Random(seed)
        t0 = time.time()
        out = []
        while len(out) < nmax and time.time() - t0 < tbudget:
            out.append(block_walk(a, 0, J, rnd)[0])
        return (kind, a, J), np.array(out, np.int32)
    if kind == "coupled":
        # chain driven by the same coins as a size walk: log2(x) starts at log2(m), -1 per even step, +theta-1 per odd step;
        # the orbit "ends" when the size first falls to kappa bits, kappa = 4,3,2,1,0.
        _, a, B, n, seed = args
        rnd = random.Random(seed)
        grb = rnd.getrandbits
        res = np.zeros((n, 6), np.int32)
        kap = (4.0, 3.0, 2.0, 1.0, 0.0)
        up = TH - 1.0
        for w in range(n):
            size = B - 1 + math.log2(1.0 + rnd.random())
            d = a; c = 0; tau = 0; j = 0; nxt = 0
            buf = 0; nb = 0
            while nxt < 5:
                if nb == 0:
                    buf = grb(60); nb = 60
                p = buf & 1; buf >>= 1; nb -= 1
                j += 1
                if p:
                    size += up
                else:
                    size -= 1.0
                if tau == 0:
                    if c & 1 == 0:
                        if p:
                            c = (3 * c + 1 - P3[d]) >> 1
                        else:
                            c >>= 1
                    else:
                        if p == 0:
                            d += 1
                            if d >= len(P3):
                                ext(d + 8)
                            c = (3 * c + 1) >> 1
                        elif d >= 1:
                            d -= 1
                            c = (c - P3[d]) >> 1
                        else:
                            d = 1
                            c = (1 - 3 * c) >> 1
                    if d == 0 and c == 0:
                        tau = j
                while nxt < 5 and size <= kap[nxt]:
                    res[w, 1 + nxt] = j
                    nxt += 1
            res[w, 0] = tau
        return (kind, a, B), res

def surv(times, j):
    n = times.size
    s = float(((times == 0) | (times > j)).mean())
    return s, math.sqrt(max(s * (1 - s), 1e-12) / n)

if __name__ == "__main__":
    mode = sys.argv[1]
    t0 = time.time()
    if mode == "short":
        out = {}
        # ---- validation of block_walk against plain_walk, same coins
        nval = 0; bad = 0; merged = 0
        for seed in range(3000):
            st = [(1, 0), (2, 0), (3, 0), (7, 0), (0, 1), (12, 0)][seed % 6]
            J = 2500 if seed % 50 else 20000
            r1 = plain_walk(st[0], st[1], J, random.Random(seed))
            r2 = block_walk(st[0], st[1], J, random.Random(seed))
            nval += 1
            merged += r1[0] > 0
            if r1 != r2:
                bad += 1
        out["validation"] = {"walks": nval, "mismatches_(merge step, final d, final c)": bad, "merged": merged}
        print("validation block_walk vs plain_walk:", out["validation"], f"[{time.time()-t0:.0f}s]", flush=True)
        # ---- exact enumeration of my chain vs the integer brute force of check A
        A = json.load(open("a_rules_counts.json"))["counts"]
        en = {}
        for name, st in (("3m", (1, 0)), ("9m", (2, 0)), ("27m", (3, 0)), ("n+1", (0, 1))):
            f = enum_counts(st[0], st[1], 18)
            en[name] = {"chain_enumeration_to_18": f, "equals_integer_brute_force": f == A[name]["affine_counts"][:18]}
        out["enumeration"] = en
        print("exact enumeration of the chain (no sign normalisation) vs integer brute force:",
              {k: v["equals_integer_brute_force"] for k, v in en.items()}, f"[{time.time()-t0:.0f}s]", flush=True)
        jobs = []
        jobs += [("plain", 1, 620, 10000, 1000 + k) for k in range(40)]
        for a in (2, 3, 4):
            jobs += [("plain", a, 310, 10000, 2000 + 100 * a + k) for k in range(20)]
        for a in (5, 6, 7):
            jobs += [("plain", a, 310, 10000, 3000 + 100 * a + k) for k in range(10)]
        for a in (2, 3):
            jobs += [("block", a, 2467, 5000, 4000 + 100 * a + k) for k in range(10)]
        jobs += [("coupled", 1, 64, 10000, 5000 + k) for k in range(30)]
        jobs += [("coupled", 2, 64, 10000, 6000 + k) for k in range(10)]
        res = {}
        with Pool(4) as pool:
            for key, arr in pool.imap_unordered(job, jobs, chunksize=1):
                res.setdefault(key, []).append(arr)
        res = {k: np.concatenate(v) for k, v in res.items()}
        np.savez("c_short.npz", **{"%s_%d_%d" % k: v for k, v in res.items()})
        exact = {1: {8: 1 - 0.12109375, 16: 1 - 0.2231597900390625, 30: 1 - 0.2852070862427354},
                 2: {8: 1.0, 16: 1 - 0.0373687744140625, 30: 1 - 0.1021390026435256},
                 3: {8: 1.0, 16: 1 - 0.0179443359375, 30: 1 - 0.059071783907711506}}
        note308 = {1: 0.479, 2: 1 - 0.399, 3: 1 - 0.352, 4: 1 - 0.300, 5: 1 - 0.270, 6: 1 - 0.232, 7: 1 - 0.204}
        ch = {}
        for a in range(1, 8):
            key = ("plain", a, 620 if a == 1 else 310)
            tms = res[key]
            rec = {"walks": int(tms.size)}
            for j in (8, 16, 30, 60, 298, 304, 305, 308, 309):
                s, se = surv(tms, j)
                rec["S(%d)" % j] = (round(s, 5), round(se, 5))
            if a == 1:
                for j in (463, 617):
                    s, se = surv(tms, j)
                    rec["S(%d)" % j] = (round(s, 5), round(se, 5))
            if a in exact:
                rec["exact_S(8,16,30)"] = [round(exact[a][j], 5) for j in (8, 16, 30)]
                rec["z_vs_exact"] = [round((surv(tms, j)[0] - exact[a][j]) / max(surv(tms, j)[1], 1e-9), 2) for j in (16, 30)]
            rec["note_chain_value_at_308"] = note308[a]
            ch[a] = rec
            print(f"chain start ({a},0):", rec, flush=True)
        out["chain_short"] = ch
        for a in (2, 3):
            tms = res[("block", a, 2467)]
            rec = {"walks": int(tms.size), "S(308)": surv(tms, 308), "S(1234)": surv(tms, 1234), "S(2467)": surv(tms, 2467),
                   "authors_json_S(1234)": {2: 0.3995, 3: 0.43315}[a], "authors_json_S(2467)": {2: 0.30615, 3: 0.3347}[a]}
            out["chain_a%d_long" % a] = rec
            print(f"chain start ({a},0) to 2467:", rec, flush=True)
        for a in (1, 2):
            r = res[("coupled", a, 64)]
            rec = {"walks": int(r.shape[0])}
            for i, kappa in enumerate((4, 3, 2, 1, 0)):
                fp = r[:, 1 + i]; tau = r[:, 0]
                un = (tau == 0) | (tau > fp)
                p = float(un.mean())
                rec["kappa=%d" % kappa] = {"unmerged_at_passage": round(p, 5), "se": round(math.sqrt(p * (1 - p) / un.size), 5),
                                           "mean_passage_step": round(float(fp.mean()), 2), "sd_passage_step": round(float(fp.std()), 2)}
            out["coupled_a%d_64bit" % a] = rec
            print(f"coupled model, start ({a},0), 64-bit sizes:", rec, flush=True)
        json.dump(out, open("c_short.json", "w"), indent=1, default=str)
    elif mode == "long":
        J = int(sys.argv[2]); tb = float(sys.argv[3]); nproc = 4
        jobs = [("long", 1, J, 10 ** 9, 777000 + k, tb) for k in range(nproc)]
        with Pool(nproc) as pool:
            parts = pool.map(job, jobs, chunksize=1)
        tms = np.concatenate([p[1] for p in parts])
        np.save("c_long_%d.npy" % J, tms)
        print(f"long run: {tms.size} walks from (1,0) to {J} steps [{time.time()-t0:.0f}s]")
    print(f"total {time.time()-t0:.0f}s")
