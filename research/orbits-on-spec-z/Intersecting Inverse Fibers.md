---
tags: [spec-z, inverse-fibers, prime-packets, sieve, lean, proof-gap]
status: exact-identities-and-finite-computation
created: 2026-12-13
---

# Intersecting Inverse Fibers (S22)

Follow-up to [S19/S20](./Prime%20Orbit%20Generic%20Boundary.md). The goal was to see whether intersecting prime-conditioned landing boundaries can narrow the Collatz proof gap, and express the useful part using the existing Lean certificate theorem.

**Verdict.** There is a precise new way to organize finite exclusions using the repository's arithmetic geometry. It is closely related to classical lower-path merging, not a proof of Collatz. The mixed-depth sieve removes additional candidate classes in the finite computation, but gives identical final survivor counts for the two signs at the tested depth. Local prime-tuple restrictions do not furnish a global sign-sensitive theorem. The Lean module is an uncompiled draft, not kernel-verified.

## 1. The prime-packet experiment

Fix a shortened length k and odd count s. Group every odd-start word by c modulo 3^s. In a group put C=max(c_i) and offsets delta_i=(C-c_i)/3^s. Choose r modulo 2^k for the word with carry C. Then all the starts r+2^k*t+delta_i have the same endpoint at step k. Their parity words are guaranteed by PoSW.certificate. A prime packet is locally admissible iff its offsets do not exhaust every residue modulo any prime q. It suffices to test q <= number of offsets; 2 never obstructs a packet of odd starts. This means the intersection of the escaping-prime profinite landing sets is nonempty, not that simultaneous primality is proved. Dickson's conjecture would give infinitely many prime packets for each admissible family.

**Verified, exact census of all odd-start parity words, NOT just first-drop words:**

| k | packets of multiplicity >=3 | admissible | blocked | maximum multiplicity |
|---:|---:|---:|---:|---:|
| 10 | 8 | 6 | 2 | 3 |
| 11 | 41 | 30 | 11 | 4 |
| 12 | 125 | 83 | 42 | 5 |
| 13 | 304 | 174 | 130 | 6 |
| 14 | 669 | 335 | 334 | 8 |

At k=14, 325 packets were obstructed at 3 and 46 at 5 (37 at both). No higher obstructing prime at this depth. A blocked k=10 packet, s=3, is 725+1024t plus offsets {0,14,28}; at least one start is divisible by 3 and all exceed 3 for t>=0. An admissible k=10 packet, s=4, has base 13 and offsets {0,4,10}; t=15 gives three primes 15373, 15377, 15383 all reaching 1217 after ten steps. Primality checked by trial division; endpoint checked by direct iteration. The presence of triples here does not contradict S8: S8 restricts to coefficient first-drop words. Many general packets have already dropped.

**Why not a proof?** The least counterexample may be composite. Even for a prime start, absence of a simultaneous prime preimage is not absence of a smaller integer preimage. Prime admissibility is a restriction on the prime portion of a fiber, not on the full orbit graph. In particular proving every prime converges would still require a separate reduction covering composites.

## 2. Exact lower-inverse-fiber certificate

Write the shortened map as T and fix n>1. Let y=T^k(n). For any inverse parity word v of length l, odd count s and signed carry c, define

    z = 2^l y - c
    A = 3^s.

The certificate theorem guarantees that v gives an integer ancestor m of y iff A divides z, in which case m=z/A. There is no additional parity test. Thus a *lower inverse fiber* exists exactly when

    A | z,       0 < z < A n.

If such an m exists, n cannot be the least counterexample: the orbit of m meets that of n, and m<n. If every n>1 admits such a certificate, strong induction proves Collatz. Conversely Collatz gives a certificate by taking m=1, so unrestricted coverage is exactly equivalent to the conjecture. It is not a weaker open problem just because it uses a different language.

This combines a 3-adic integrality condition with a real height inequality. For a known forward word w of length k, odd count a, carry b, its inverse candidate is

    m = (2^l * 3^a * n + 2^l * b - 2^k * c) / (2^k * 3^s).

For fixed k,l <= K, carries have absolute value <= 3^K. If 2^l * 3^a < 2^k * 3^s and n>2*6^K, any integral m from the formula is positive and less than n: the absolute constant is <=2*6^K and the positive integer leading-coefficient difference is at least 1. At equal slopes k=l and a=s (unique factorization), c>b likewise gives a smaller m, with positivity for the same height bound. These are sufficient certificates, not a complete search for all m at smaller heights.

When s<=a, y mod 3^s depends only on the forward word. When a<s<=a+J, it depends additionally on n mod 3^J. Thus the inverse lookup needs no additional input modulus beyond 2^K*3^J in this finite search. For each s and landing residue c/2^l mod 3^s, keep the shortest inverse word (maximal carry breaks length ties). The shortest l maximizes forward slope for fixed s, and gives a valid asymptotic witness if one of the candidates does. This is the mixed-depth sieve.

Prior art: David Barina, *Improved verification limit for the convergence of the Collatz conjecture*, J. Supercomputing 81, 810 (2025), https://link.springer.com/article/10.1007/s11227-025-07337-0 , §3.2–3.3. Barina already uses the modulo 3^k predecessor sieve and the 2^k path-merging sieve. Do not claim discovery of lower-path merging or superiority to his implementation; our comparison is against explicitly defined baselines below, not his full optimized program.

## 3. Two exact infinite-family examples

All t>=0:

    T^6(64t+15) = T^6(64t+14) = 81t+20.

The larger start follows 111100, has no coefficient drop in six steps, and merges with the smaller start following 011101. Equal-depth example.

    T^14(16384t+4123) = T(13122t+3303) = 19683t+4955.

The larger start follows 11011111010100, has nine odd steps, carry 29711, and no coefficient drop at any of the fourteen prefixes. The inverse ancestor is positive and strictly smaller for all t>=0, without a large-height cutoff. This is a mixed-depth example: the 14-step forward path intersects a one-step inverse fiber.

## 4. Exact finite census and mirror

K=14, J=3, n>2*6^14=156728328192. The modulus is 2^14*27=442368. At this height coefficient survival through all prefixes is equivalent to absence of an actual forward drop in those prefixes (the carry is too small to change its sign). Start with the 734 coefficient-survivor words, crossed with all 27 ternary residues. Apply the standard modulo-9 predecessor exclusions {2,4,5,8} for 3x+1, their negatives for 3x-1. Compare equal-depth merging through depth 14 and mixed-depth forward/inverse paths of lengths at most 14. Only consider inverse words whose extra odd count is at most J, so the full mixed-depth method is not exhausted.

| Filter | +1 classes | -1 classes |
|---|---:|---:|
| Coefficient survival | 19818 | 19818 |
| Also modulo-9 sieve | 11010 | 11010 |
| Also equal-depth merging | 8895 | 11010 |
| Also mixed-depth merging | 6540 | 6540 |

The mixed-depth sieve excludes 2355 more classes than the equal-depth +1 sieve with the same modulo-9 test, or 26.48% of its remainder. Among classes compatible with primes >3 (unit residue at 3), the corresponding +1 counts are 3558 and 2616. This is a finite search-space reduction for a least counterexample, not an estimate of probability of Collatz being true and not a claim of new records. 100 excluded classes for each sign were checked independently using direct inverse-tree enumeration, with representative positive integers above the bound, verifying that the starting trajectory has not dropped and has a strictly smaller meeting path. The exact family formulas above are stronger for those two classes.

**Mirror:** mixed-depth final counts match exactly in this test. This is not a theorem that the survivor sets are conjugate, nor a proof that all larger-depth counts coincide. The strict-slope sufficient criterion loses carry sign at large height. Carry-order tie cases can distinguish the signs, as the equal-depth table shows. The mirror obstruction remains.

## 5. Lean architecture

Draft [Collatz/PrimeOrbit.lean](../../lean/CollatzHopf/Collatz/PrimeOrbit.lean) uses existing `PoSW.certificate`, `Collatz.orbit_formula`, and `Conjecture`:
- `LowerMerge`, `lowerMerge_of_certificates`, `lowerMerge_excludes_least_bad`
- `LowerInverseFiber`, `lowerMerge_iff_inverseFiber`, `conjecture_iff_inverseFiberCoverage`
- self-observation divisibility, Bézout landing divisibility equivalence, explicit modulo-3 packet obstruction
- explicit infinite residue class merger certificates for the examples above.

**Added 15 December 2026 (S25):** the module has since been compiled. Every proof went through unchanged, it is part of the `Collatz` library, and its theorems depend on the three standard axioms only. See [The Sign in the Sieve](./The%20Sign%20in%20the%20Sieve.md), which also answers the mirror question of section 4. The rest of this paragraph is the state on 13 December.

No new axioms or sorry are intentionally introduced. The local environment has no Lean/Lake binary or network access to install the specified v4.35.0-rc3 toolchain. GitHub push workflow lookup returned no runs. Hence none of the draft proof terms has been kernel-checked. It is kept out of the root import until it builds. The finite Python census is not formalized. To check in the existing repo environment:

    cd lean/CollatzHopf
    lake env lean Collatz/PrimeOrbit.lean

## 6. Decision

Continue only if the goal is an exact, reusable sieve or a genuinely new uniform inverse-fiber estimate. The current results do not settle either WordDrops/CST or NoCycle/Bounded. A promising next question is whether the full mixed-depth inverse-fiber survivors have an analytic description and whether an archimedean-sensitive bound excludes *positive integer* points, not just generic finite-local trajectories. A uniform coverage theorem would close the problem; nothing here supplies it. Do not confuse finite computations or formalizing an equivalent statement with establishing that statement.

Reproduce: python research/orbits-on-spec-z/scripts/s22_inverse_fibers.py --depth 14 --digits 3
