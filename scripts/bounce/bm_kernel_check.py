"""
Independent correctness check of the Berg-Meinardus / Opfer reformulation (verifier, 2026-10-03).

Claim under test: for h(z) = sum a_n z^n holomorphic on the unit disk, the Opfer operators
    U[h](z) = h(z) + h(-z) - 2 h(z^2)
    V[h](z) = 2 H[h](z) - h(z^3) + h(-z^3),
    H[h](z) = (1/(3z)) ( h(z^2) + lam h(lam z^2) + lam^2 h(lam^2 z^2) ),  lam = exp(2 pi i / 3)
have joint kernel K = { a : a_n = a_{T(n)} for all n >= 1 } (a_0 free), where T is the
"modified" Collatz map T(n) = n/2 (n even), (3n+1)/2 (n odd). Hence K = span{1, z/(1-z)} iff
T has a single orbit class on the positive integers, i.e. iff the Collatz conjecture holds.

Two checks:
 (A) Exact coefficient algebra with sympy-free integer arithmetic: compute the coefficient
     sequences of U[h] and V[h] for a *symbolic* basis (unit vectors e_n) and confirm that
       coeff_{2m}(U[e_n])   = 2 ([n = 2m] - [n = m])
       coeff_{6k+3}(V[e_n]) = 2 ([n = 3k+2] - [n = 2k+1])
     and all other coefficients vanish, which is exactly the system a_{2m} = a_m, a_{2k+1} = a_{3k+2}.
 (B) Numerical: build the indicator sequence of an arbitrary T-orbit class truncated at N terms,
     evaluate U[h], V[h] at random points of |z| < 0.7 with the truncated series, and confirm the
     residual is at the truncation level (0.7^N), while a non-invariant sequence gives O(1) residual.
Output: PASS/FAIL lines on stdout. No figures.
"""
import cmath
import random

LAM = cmath.exp(2j * cmath.pi / 3)


def T(n):
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


# ---------- (A) exact coefficient algebra ----------
def coeffs_U_of_unit(n, N):
    """Coefficient list (length N) of U[z^n] = z^n + (-z)^n - 2 z^{2n}."""
    c = [0] * N
    if n < N:
        c[n] += 1 + (-1) ** n
    if 2 * n < N:
        c[2 * n] -= 2
    return c


def coeffs_V_of_unit(n, N):
    """Coefficient list of V[z^n] = 2 H[z^n] - z^{3n} + (-z^3)^n.
    H[z^n] = (1/3z) z^{2n} (1 + lam^{n+1} + lam^{2(n+1)}) = z^{2n-1} * [n = 2 mod 3]."""
    c = [0] * N
    if n % 3 == 2 and 2 * n - 1 < N:
        c[2 * n - 1] += 2  # exact: 1 + lam^{n+1} + lam^{2n+2} = 3 when 3 | n+1
    if 3 * n < N:
        c[3 * n] += -1 + (-1) ** n
    return c


def check_A(N=400):
    ok = True
    for n in range(0, N // 3):
        cu = coeffs_U_of_unit(n, N)
        for j, v in enumerate(cu):
            expect = 0
            if j % 2 == 0:
                m = j // 2
                expect = 2 * ((n == 2 * m) - (n == m))
            if v != expect:
                ok = False
                print(f"FAIL A/U n={n} j={j} got {v} expect {expect}")
        cv = coeffs_V_of_unit(n, N)
        for j, v in enumerate(cv):
            expect = 0
            if j % 6 == 3:
                k = (j - 3) // 6
                expect = 2 * ((n == 3 * k + 2) - (n == 2 * k + 1))
            if v != expect:
                ok = False
                print(f"FAIL A/V n={n} j={j} got {v} expect {expect}")
    print(f"(A) exact coefficient identities for all unit vectors n < {N//3}, N={N}: {'PASS' if ok else 'FAIL'}")
    print("    => U[h]=0 <=> a_{2m}=a_m (m>=1);  V[h]=0 <=> a_{2k+1}=a_{3k+2}=a_{T(2k+1)} (k>=0);  a_0 free.")
    return ok


# ---------- (B) numerical evaluation on an orbit-class indicator ----------
def orbit_class_indicator(seed, N):
    """a_n = 1 if the T-orbit of n meets the T-orbit of `seed` (within N), else 0. a_0 = 0.
    Built by closure: n ~ T(n). Union-find over 1..N-1 (orbits may leave the window; we
    only use edges n -> T(n) with T(n) < N, which still gives a T-invariant indicator
    restricted to the window up to truncation effects at the top)."""
    parent = list(range(N))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for n in range(1, N):
        t = T(n)
        if t < N:
            parent[find(n)] = find(t)
    root = find(seed)
    return [0] + [1 if find(n) == root else 0 for n in range(1, N)]


def series(a, z):
    s = 0j
    p = 1 + 0j
    for c in a:
        s += c * p
        p *= z
    return s


def U(a, z):
    return series(a, z) + series(a, -z) - 2 * series(a, z * z)


def H(a, z):
    w = z * z
    return (series(a, w) + LAM * series(a, LAM * w) + LAM**2 * series(a, LAM**2 * w)) / (3 * z)


def V(a, z):
    return 2 * H(a, z) - series(a, z**3) + series(a, -(z**3))


def check_B(N=600, trials=20, r=0.7, seed=27):
    random.seed(1)
    a = orbit_class_indicator(seed, N)
    # how many classes does the window see? (all 1 if Collatz holds in-window and the window is closed)
    n_ones = sum(a)
    worst = 0.0
    for _ in range(trials):
        z = r * cmath.exp(2j * cmath.pi * random.random()) * random.random() ** 0.25
        worst = max(worst, abs(U(a, z)), abs(V(a, z)))
    # control: a non-invariant sequence (indicator of odd numbers)
    b = [0] + [n % 2 for n in range(1, N)]
    ctrl = 0.0
    for _ in range(trials):
        z = r * cmath.exp(2j * cmath.pi * random.random())
        ctrl = max(ctrl, abs(U(b, z)), abs(V(b, z)))
    tol = 50 * r ** (N // 3)  # truncation level: V uses z^{3n}, U uses z^{2n}; conservative
    print(f"(B) orbit-class indicator of seed {seed}, N={N}: ones={n_ones}; max |U|,|V| at {trials} pts "
          f"(|z|<={r}) = {worst:.3e}  (truncation tol {tol:.1e}) -> {'PASS' if worst < 1e-6 else 'FAIL'}")
    print(f"    control (indicator of odd n, NOT T-invariant): max |U|,|V| = {ctrl:.3e} -> "
          f"{'PASS (O(1), as expected)' if ctrl > 1e-2 else 'FAIL'}")
    return worst < 1e-6 and ctrl > 1e-2


if __name__ == "__main__":
    okA = check_A()
    okB = check_B()
    # Delta_2 membership
    N = 300
    one = [1] + [0] * (N - 1)
    geo = [0] + [1] * (N - 1)
    z = 0.5 + 0.3j
    print(f"Delta_2: |U[1]|,|V[1]| = {abs(U(one,z)):.1e},{abs(V(one,z)):.1e};  "
          f"|U[z/(1-z)]|,|V[z/(1-z)]| = {abs(U(geo,z)):.1e},{abs(V(geo,z)):.1e}")
    print("OVERALL:", "PASS" if (okA and okB) else "FAIL")
