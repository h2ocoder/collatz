# Langlands-adjacent loop — FINISHED 2026-10-03 ~05:50

## MORNING SUMMARY
All seven agenda items done; every finding skeptic-verified; nothing claimed about RH or Collatz convergence.
Full write-up: scripts/eisenstein_rules/README.md, sections "Langlands-adjacent structure, part 1" and "part 2".

1. **Hecke zeros.** L(s, chi_1), chi_1 = (p/|p|)^6, is the weight-7 **level-3** CM newform LMFDB 3.7.b.a (not level 27 as
   guessed); chi_2 is 3.13.b.a. First 19 zeros (gamma < 40) to 1e-12, matching LMFDB to 3.5e-13; zero count checked.
2. **The prime staircase is a sum of waves — verified.** The chi_1-weighted von Mangoldt staircase of the 141,448 cached
   Eisenstein primes, Gaussian-smoothed in log x, equals the sum over the 19 zeros to rms 1.6e-12. Sharp staircase: first
   k zeros explain 27/37/52/62/71% of variance (k = 1/2/5/10/19), equal to the GRH-plus-independence budget. Periodogram
   peaks land on the zeros. Closes the earlier "zero heights not resolvable" remark (the old gamma ~ 1.2-2.1 trend was the
   chi_2 zero at 2.77 through a short window). INSTANTIATES the explicit formula; classical.
3. **Cycle-count Dirichlet series.** D(s) = sum_p c(theta6) N^-s = c_0 P_0 + 2 sum c_m P_m, P_m = prime sums of
   L(s, chi_{2m}) (only EVEN characters: rho = pbar/p doubles the angle). Exact on the cache (6e-13); |c_m| ~ m^-2 exactly
   (skeptic-corrected from m^-2.2); converges absolutely for Re s > 1; log branch point at s = 1; not meromorphic. "A
   superposition of GL(2) L-functions" is true in exactly that sense and implies nothing further. INSTANTIATES Serre's
   equidistribution-via-L-functions.
4. **Sato-Tate framing.** theta6 equidistribution IS CM Sato-Tate at split primes; c(theta6) is a function of the normalised
   Hecke eigenvalue |a(p)|/(2p^3) = cos(pi phi6). All GRH-effective equidistribution bounds are vacuous at our N (10^2-10^4
   too weak); the measured regularity is consistent with, not implied by, GRH; the block/sector-variance deficit is
   Rudnick-Waxman-type rigidity (an RMT conjecture). ANALOGOUS.
5. **Non-injective primes — a theorem, and prior art.** The resonance map is injective iff q is a cuban prime 3t^2+3t+1 or
   q = a^2 - a + 1 (p nearest to a 30-degree ray; 8988/8988 primes <= 2e5; 'if' proved symbolically). This is Theorem 1 of
   Pluta et al., JMIV 2018 (bijective digitized rotations on the hex grid). No congruence/Chebotarev content; primality not
   used. Corrections to our earlier claims: "non-injectivity is new" -> prior art; "about half the primes" -> small-q
   artefact (2% at 2e5; injective primes are O(sqrt x / log x)).
6. **Langlands texts, classified.** Problems 1970 p. 17 (automorphic induction from a quadratic field as the first
   functoriality), p. 22 ("I can make no guesses" about the distribution of {t_p}); Euler Products intro (the GL(1) family
   {L(s, chi^n)} = ours); Beyond Endoscopy sec 1.3 case E = our CM forms. Guard: the "dihedral with centre of order 6"
   example has nothing to do with the six units of Z[w]. Collatz / discretised rotations: UNRELATED to anything found.
7. **Synthesis** written to the README (part 2), with the dictionary table and the paragraph on why none of it bears on
   RH or 3x+1.

Also done tonight: direction-1 "angle staircase from character waves" (exact Fourier identity; the only arithmetic
content is the 0.5x shrinkage of low Hecke sums = Rudnick-Waxman rigidity in another basis).

## Housekeeping for the morning
- Uncommitted working-tree changes made by agents: docs/Conjectures/Bit Destruction Bound.md and site/proofs/bit-destruction.md
  (the s = 53 slow-set correction, correct — review and commit); ~100 new files under scripts/bounce/ and scripts/bounce/langlands_loop/.
- site/journey/binary-engine.md still says slow sets "correspond to the convergents" (should be approximations from above
  incl. semiconvergents) — not edited (site/ was off-limits to the loop).
- The two artifact pages (Collatz on the Hexagonal Lattice; Two Intuitions, Tested) need the injectivity correction
  (prior art: Pluta et al. 2018; "half the primes" -> small-q) — being applied now.

## Agenda
| # | item | status |
|---|------|--------|
| 1 | Hecke zeros | done, verified 0.97 |
| 2 | Explicit formula | done, verified 0.97 |
| 3 | Cycle-count Dirichlet series | done; two findings downgraded by skeptic (decay exactly m^-2; smooth-m enrichment only m <~ 255) |
| 4 | Sato-Tate + GRH-effective | done, verified 0.97 / 0.90 |
| 5 | Injectivity criterion | done, verified 0.96 / 0.95; = Pluta et al. 2018 Thm 1 |
| 6 | Langlands literature | done, verified 0.93 / 0.90 |
| 7 | Synthesis | done (README part 2) |

## Log
- 02:30 STATE created; angle staircase quick look.
- 02:35 wf_cf31b779-46d launched (items 3-6).
- 02:48 wf_25768eb9-3a0 (items 1-2) completed and verified.
- 02:50 usage limit; loop paused.
- 05:25 resumed; items 1-2 appended to README; wf_cf31b779-46d resumed from cache.
- 05:45 wf_cf31b779-46d completed: 12 agents, 0 errors; items 3-6 verified.
- 05:50 README part 2 (synthesis) written; memory updated; loop finished.
