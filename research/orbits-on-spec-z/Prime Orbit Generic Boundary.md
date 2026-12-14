---
tags: [spec-z, primes, frobenius, profinite, dropping-words, collisions, audit]
status: research-note
created: 2026-12-13
---

# Prime Orbit Generic Boundary (S19/S20)

**Question.** Can a prime's own Collatz trajectory be related to the generic point of Spec Z? Can the multiplicative and dynamical factorisations of S13 be related in a way that retains information discarded by the 2-adic tree?

**Verdict.** Yes, in two exact senses, with a new prime-conditioned landing law and a connection to prime tuples. None proves Collatz. This note is a focused audit and extension, not an independent certification of the whole repository. No claim of priority in the mathematical literature.

## Plan and definitions

1. Recheck S1, S2, S4, S7, S8, S13, S14, S18.
2. Define self-observation as reduction at a moving prime, and global observation as a trajectory in the profinite integers.
3. Derive finite-local tests, including the mirror, and independently reproduce S8's first collision counts.
4. Identify what cannot be inferred about positive integral points; propose the next research question.

Use the shortened map T(x)=x/2 for even x, (3x+1)/2 for odd x. For a word w of length e, with s odd steps, write T_w(x)=(A x+c)/B, A=3^s, B=2^e. The repository's original-map dropping class label is e+s. A coefficient first-drop word has A/B<1 at its end and A_i/B_i>1 at every nonempty proper prefix. A true first drop additionally tests the real inequality T_w(n)<n. In the + map the latter requires n>c/(B-A). Throughout, actual first-drop assertions are either checked directly or restricted to sufficiently large inputs in a fixed word cylinder. This distinction matters (CST remains open).

## 1. Moving-prime self-observation (proved here, elementary)

For every prefix i of w, T_i(p)=a_i p+b_i, with a_i=3^{s_i}/2^i, b_i=c_i/2^i. At an odd starting prime p, reduction at (p) gives T_i(p) mod p=b_i mod p. For p>=5 the difference T_i(p)-b_i has p-adic valuation exactly 1; for input np it has valuation 1+v_p(n). The normalized displacement (T_i(p)-b_i)/p is exactly a_i, not an approximation. Thus the marked moving prime separates the affine scale and intercept. This is the same affine decomposition underlying S14, with a different geometric interpretation.

**Actual Zariski closure.** Fix an odd-start parity word w of length e, corresponding to an odd residue r mod 2^e. In affine (e+1)-space over R=Z[1/2], consider the points in fibers (p) with coordinates (T_0(p),...,T_e(p)) mod p, for primes p congruent to r. They lie on the section x_i=b_i (including b_0=0). Every polynomial vanishing on those points restricts along the section to an element of R divisible by infinitely many primes (Dirichlet), hence zero. The Zariski closure is exactly this section, whose generic fiber is the rational tuple (b_0,...,b_e). At fixed depth, the union over the finitely many odd-start words gives a finite union of sections; over Q their tuples are distinct (different forced branches at a nonnegative intercept give different next intercepts). Compatible depths give a family of rational intercept paths indexed by odd-start infinite parity words. This is a genuine scheme-level closure statement at finite depth, not a definition of an absolute shtuka. The forced-word intercept path starting at 0 is NOT the actual Collatz orbit of 0; its branch labels come from the moving primes.

**Self-return bound.** For odd-start words, 0<c_i<=3^i-2^i. If p>3^i-2^i, then p does not divide T_i(p). For any fixed depth i, self-returns are therefore exceptional among growing primes. The exact test is p | c_i. This gives a testable per-word self-return lens rather than assuming the moving observer is an independent random prime.

## 2. The global boundary (proved here from Dirichlet and CRT)

Let Zhat=product_q Z_q and U=Zhat^* = product_q Z_q^*. The map T extends continuously to Zhat, using the parity of the 2-coordinate and dividing in the even ideal 2 Zhat. The orbit map O(x)=(x,T(x),...) is continuous and a topological embedding (the first coordinate recovers x).

The closure of the positive primes in Zhat is the primes union U. Proof: a net of distinct primes eventually avoids each finite set of primes, so every accumulation point is a unit at every q. Conversely every basic neighborhood of a unit is a reduced residue class modulo M, containing infinitely many primes by Dirichlet. Each actual prime is isolated in this prime subspace by its own divisibility coordinate. For a fixed odd-start word w the escaping-prime closure is U intersect C_w, where C_w is the parity cylinder at 2.

Let X=Spec Z with the Zariski topology, and G={((p),p): p odd prime} in X x Zhat. Then closure(G)=G union (X x U). For units, every basic neighborhood at every point of X excludes at most finitely many prime labels, and the residue cylinder has infinitely many primes. For a nonunit coordinate at q, a neighborhood forces prime p=q; its singleton graph is closed. Restricting to a word replaces U by U intersect C_w. Applying O gives the corresponding global orbit boundary. Compare the purely 2-adic closure X x Z_2^*: it loses the finite-prime unit constraints.

**Factorisation strata.** Let Omega(n) count prime factors with multiplicity. For any k>=1, the closure of the positive integers n with Omega(n)=k consists of those integers and the union of r U over positive integers r with Omega(r)<=k-1. Indeed, an accumulation point with at least k prime factors in its local valuations forces those k factors into every sufficiently close integer and therefore forces a single n. A point with fewer has the form r u. Approximate u modulo any M by a product of k-Omega(r) large primes, all coprime to M and r, by choosing the first factors and using Dirichlet to choose the last in the needed unit residue. This proves the assertion. In particular each fixed-factor family r*p has escaping boundary r U. The strata retain precisely the finite factors that have not escaped to infinity, including multiplicities. They do NOT retain the actual factorisation of each approximating integer. This is one precise bridge between the two factorisations in S13.

## 3. Prime-conditioned landing law (proved here)

For any fixed odd-start word, c is odd (first odd term at position 0) and c is nonzero mod 3 (last odd term). Thus gcd(c,6)=1. The affine identity B d=A n+c implies

    gcd(d,c)=gcd(n,c).

For primes in C_w, every q|c is forbidden from dividing the destination except the isolated input p=q. This is not the same as the uniform integer-start population in S1/S7.

Let q>=5 be a fixed observer prime and j>=1. Prime starts in C_w are asymptotically uniform over the units mod q^j by the prime number theorem in arithmetic progressions and CRT. The affine map is a permutation modulo q^j. Its image is exactly the residues y with B y-c not divisible by q. Consequently

    Prob(q^j | d | prime start, w) = 0                  if q|c,
                                   1/phi(q^j)          otherwise.

This is a limiting frequency over starting primes, not over time along an orbit. It is unconditional for fixed moduli; no GRH needed. At 3, the stronger boundary constraint is v_3(d-b)=s (b=c/B), not merely v_3(d-b)>=s. At 2, the parity cylinder maps onto Z_2. Thus S2's 3-adic landing ball refines to a shell on the prime boundary, and every q>=5 contributes one excluded residue class. For fixed r*p the analogous image condition is v_q(Bd-c)=v_q(A)+v_q(r).

For several times i and a fixed q>=5, put z_i=-c_i/3^{s_i}. Divisibility q^j | T_i(n) means n=q-adically congruent to z_i mod q^j. Joint divisibility at equal precision is possible exactly if the roots coincide mod q^j and are units. Different fixed observer primes are asymptotically independent by CRT/PNT in progressions. This supplies finite-dimensional distributions for prime-start orbit observables, including time correlations. Consecutive odd steps change the root by a q-adic unit, whereas halving leaves it unchanged.

Example: w=1100 (class 6) gives d=(9p+5)/16, p=3 mod 16. No such landing is divisible by 5. In the finite census p<=1,000,000 the mod-5 landing counts were [0,2439,2489,2452,2458]. The limiting frequencies are [0,1/4,1/4,1/4,1/4], not [1/5,...]. See script.

## 4. Collisions refine into prime-tuple problems (proved here; finite tests)

S8's same-(e,s) landing collision means c_i=c_0-A delta_i, with integer offsets delta_i. Its common road can be parameterized by n_i=r+delta_i+B t. Equal affine destination follows immediately. Choose t large enough that these are actual first drops. A common generic prime landing in the global boundary exists exactly when the family of offsets is admissible: for every odd prime q, the residues {-delta_i mod q} do not cover all of F_q (B is invertible at q), and all starts are odd at 2. The proof is coordinatewise in Zhat: choose t_q outside the forbidden classes at each q, and assemble. For pairs of odd starts there are at most two forbidden residues at every odd q, so all such families are admissible. For higher multiplicity collisions the local test is nontrivial (e.g. three offsets covering all residues at 3 are forbidden). Existence of a generic landing does not prove simultaneous primality of actual starts; infinitude of those starts is a case of Dickson's conjecture for affine linear forms. Individual instances can be found by exact computation.

Independent enumeration: for s=20,21,22,23,24, the counts were 0,0,5,20,267, matching S8. A coefficient first-drop word of e=ceil(log_2(3^s)) has odd positions k_i<=floor(log_2(3^i)), zero-based. The minimum c=3^s-2^s; maximize remaining positions to prune high constants. In this range the spread is <8*3^s and constants of colliding words differ by nonzero multiples of 4*3^s (S2). For the high constants c>=c_min+4*3^s, subtract 4*3^s, recover positions independently using successive 2-adic valuations, and check all positions. This is exhaustive within the stated range, not a random search. It reproduces all five s=22 pairs exactly.

Search each of S8's five class-57 pairs at n=r+2^35*t, n+4, 0<=t<10000. Deterministic Miller-Rabin for n<2^64 and direct iteration give counts 28,27,18,29,28 (130 distinct pairs). For example 66,797,534,203 and 66,797,534,207 first drop after 35 shortened steps (22 odd), both to 61,006,791,736. Prime-pair search cross-checked with SymPy. The smallest example found in these five bounded families is this one, not claimed globally minimal across all classes. The results do not prove infinitude.

## 5. The archimedean obstruction and a geometric survivor boundary

For fixed w, T_w(n)-n=(c-(B-A)n)/B. Therefore after n>c/(B-A), a coefficient first-drop word is an actual drop, since all preceding coefficients exceed 1. For arbitrary n do not assume equality of actual and coefficient stopping time. The sign-sensitive information is exactly the threshold and positivity, not the local cylinder alone.

Let E be the infinite parity sequences whose every nonempty prefix has 3^{s_i}>2^i. Its Haar probability is zero (strong law; threshold theta=log(2)/log(3)>1/2). Its Hausdorff dimension in the binary prefix metric is H_2(theta)=0.9499555271883305. Upper bound: the number of length-k possible prefixes is bounded by the binomial upper tail with s>=theta*k, giving exponential rate H_2(theta). Lower bound: take independent Bernoulli digits of frequency a>theta. Their random walk s_i-theta*i has positive drift; a sufficiently long initial run of ones gives positive probability of staying positive forever (the infimum of the future walk is almost surely finite). On that event the Bernoulli measure has almost-sure local dimension H_2(a), by the strong law applied to cylinder masses. The mass distribution principle gives dim(E)>=H_2(a); let a decrease to theta. This is a geometric form of the known Terras large-deviation exponent, not claimed new. By the parity isometry it holds in Z_2 as well. E is the coefficient survivor set, not the full set of hypothetical positive counterexamples. CST would identify relevant first-drop behavior, but is itself open. Prime density meets every finite prefix, including survivor prefixes, and cannot exclude points of this measure-zero, large-dimension boundary.

Adjoining the real coordinate to the full diagonal integer embedding makes the integer set discrete; sequences of distinct positive primes escape to +infinity rather than converge to a finite real number. Thus a compactification that retains finite-prime data and +/-infinity must explicitly deal with the noncompact diagonal, not claim compact local data identify positivity. The mirror T_-(x)=-T_+(-x) conjugates all local formulas; the archimedean positive cone is exchanged with the negative cone. These lenses are sign-blind unless the positivity condition is retained. Sign-blind lemmas can still be useful in combination with sign-sensitive ones; the mirror is a diagnostic, not an impossibility theorem.

## 6. Focused audit of prior notes

- S2: affine formula, 2-adic domain, 3-adic landing lock and product formula check out algebraically. Full S-arithmetic geometry not independently audited. Prime input shell above is strictly finer than ball.
- S4: Frobenius dictionary is correct as a function of the element, not an identification of a class with a single element. GRH/LI bias calculations and 10^9 census not rerun.
- S7: its detailed theorem is about varying start across a full residue period; its introductory wording about one term in p^j along an orbit is too strong. The note itself acknowledges this distinction. Prime inputs have a different law (section 3).
- S8: first collision counts reproduced exactly, with direct iteration and new prime-pair examples. Larger search through s=30, the 2^33 exhaustive minimum claim, and heuristics were not rerun. Statements equating coefficient words and actual first-drop words require the real threshold or CST.
- S13: uniqueness of successive true drops and reversal from 1 is sound. Prefix-free and exact independence claims are sound for coefficient first-drop words under Haar measure; actual first drops need CST/threshold and termination qualifications. E.g. the initial block containing 1 or 2 cannot have the claimed exact actual successive-drop counts for every word pair (1 has no true drop; 2 stops at 1).
- S14: fixed point x=c/(B-A) and scaling identity check out. For the mirror signs reverse, and the 3-adic shell still holds. No proof of Collatz.
- S18: parity isometry and boundary shift are classical Bernstein-Lagarias; not a proof that every positive integer has eventually periodic parity.
- S17: Deninger's construction concerns continuous-time dynamics attached to arithmetic schemes, with prime-related periodic orbits; the present finite-depth sections are not that construction. No use of an unpublished absolute shtuka definition.

## 7. Next experiments and open questions

1. Enumerate higher-multiplicity collisions and classify local inadmissibility, then compare collision multiplicity in the 3-adic ball versus the global prime boundary. This may discover structural exclusions absent from S8.
2. For each class measure the prime-conditioned destination valuation laws, including several times and several primes, against the exact conditional CRT predictions. Use random integer starts as a control and avoid conflating prime/start averages with time averages.
3. Study the inverse branch relation on fixed-factor strata and ask whether arithmetic conditions on c interact with real height bounds or positivity to rule out an actual survivor. A pure local restriction cannot settle this because of the mirror.
4. Formalize the elementary gcd identity and collision-admissibility lemma in Lean if useful. No Lean code or full repo test suite run in this pass.

References: [S2](./Three%20Points.md), [S4](./Primes%20as%20Loops%20Around%202.md), [S7](./The%20Powers%20of%20a%20Prime.md), [S8](./Two%20Numbers%20With%20One%20Drop.md), [S13](./Two%20Factorisations.md), [S14](./Drops%20Built%20From%20Loops.md), [S18](./Paths%20to%20the%20Boundary.md); Bernstein & Lagarias, The 3x+1 Conjugacy Map (1996), https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13 ; Lagarias, The 3x+1 Problem and Its Generalizations (1985), section 2.2; Deninger, Primes, knots and periodic orbits, https://arxiv.org/abs/2301.11643 ; Dirichlet theorem and prime number theorem in arithmetic progressions; Dickson's conjecture for linear forms.

Reproduce: python research/orbits-on-spec-z/scripts/s20_prime_landings.py
