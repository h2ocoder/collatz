export const meta = {
  name: 'hex-prime-locality',
  description: 'Test the primes/RH hypothesis in its hexagonal-lattice form: within-rule factorisation dependence, and across-family regularity of resonance statistics over primes',
  phases: [
    { title: 'Probe', detail: 'two probes with code' },
    { title: 'Verify', detail: 'two skeptics per top finding' },
  ],
}

const CONTEXT = `
You are one investigator in a research fan-out on Collatz-type maps on the Eisenstein integers (hexagonal lattice). Work in the repo at /c/repos/collatz (Windows; use Git Bash paths). Run Python with:
  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 <script>
(numpy, matplotlib, mpmath, pandas available). Write new scripts under /c/repos/collatz/scripts/bounce/ (create if needed), each with a header docstring; save figures as PNG there; matplotlib.use("Agg").

Read first: /c/repos/collatz/scripts/eisenstein_rules/README.md (full record of this week's work) and skim the code you will reuse: scripts/eisenstein_rules/explore.py (Eisenstein arithmetic: mul, norm, to_complex, UNITS, PI, pi_divides, div_pi, make_rule for the mod-3 family A rule), modulus_scan2.py (Prime, Modulus, make_rule for general modulus rules, small_rep), cycles.py (sweep_cycles returning cycle classes and basins), resonance3.jsonl (59 primes: rep, theta6, cycle-class counts), hecke_bias.py (theta6 for all split primes, model_count = tongue model). The venv python runs these directly; import them with sys.path.insert(0, "/c/repos/collatz/scripts/eisenstein_rules").

Established facts you may rely on:
- Rule family: divide by the modulus prime p when p | z, else z -> mu z + c(z) with c(z) the smallest representative of -mu z mod p (so the result is divisible by p). The kick c(z) depends ONLY on z mod p. Family A (mod 3): pi | z -> z/pi, else z -> 2z + u where z = u (mod 3), u a unit; every start reaches one universal 18-cycle.
- Resonance: mu = pbar (N(mu) = N(p)) makes the coprime step a rotation by theta = arg(mu/p)/2pi plus bounded kick; intrinsic rotation number theta6 = {6 theta}; cycle-class count over 59 primes is a Diophantine property of theta6 (proximity to small rationals), R^2 0.70; tongue model predicts counts to ~1.3x.
- Hecke: theta6 over split primes is equidistributed; prime angle sums are SUB-random (|S_m|/sqrt N ~ 0.14-0.6 vs 0.886 iid); the mean tongue-model count over the first N primes converges to the uniform expectation (181.8) from below (bias -55 at N=59, -7.6 at N=16892).
- Eisenstein primes: split rational primes q = 1 mod 3 give p with N(p) = q; inert primes q = 2 mod 3 give Eisenstein primes of norm q^2; pi = 1 - w has norm 3. An Eisenstein integer z is prime iff N(z) is a rational prime, or z is a unit times an inert rational prime.

The project lead's hypothesis, in his words: "if Collatz truly does always go to 1 for each number and avoids loops, it has to do with the distribution of primes, because if a prime was out of place it would imply Collatz would act weird in the locality of that prime since it would have an anomalous prime factorization" — and he means the HEXAGONAL-LATTICE Collatz, not 3x+1. Your job is to give this hypothesis the fairest, sharpest test you can, and report what survives.

Culture: never overclaim; every number from code you ran; label findings established / suggestive / open / refuted; name prior art; watch for artifacts (restart bias, non-symmetric windows, selection effects, confounding by norm or by residue class). Your output is data for an orchestrator.
`

const PROBE_SCHEMA = {
  type: 'object',
  properties: {
    summary: { type: 'string' },
    findings: { type: 'array', items: { type: 'object', properties: {
      claim: { type: 'string' }, evidence: { type: 'string' },
      status: { type: 'string', enum: ['established', 'suggestive', 'open', 'refuted'] },
      novelty: { type: 'string' },
    }, required: ['claim', 'evidence', 'status', 'novelty'] } },
    artifacts: { type: 'array', items: { type: 'string' } },
    threads: { type: 'array', items: { type: 'string' } },
    caveats: { type: 'string' },
  },
  required: ['summary', 'findings', 'artifacts', 'threads', 'caveats'],
}
const VERDICT_SCHEMA = {
  type: 'object',
  properties: { refuted: { type: 'boolean' }, confidence: { type: 'number' }, reasoning: { type: 'string' }, corrected_claim: { type: 'string' } },
  required: ['refuted', 'confidence', 'reasoning', 'corrected_claim'],
}

const PROBES = [
  { key: 'within-rule', prompt: `${CONTEXT}
YOUR PROBE: within a fixed hex rule, does a lattice point's fate depend on its Eisenstein-prime factorisation beyond its residue classes mod the rule's own primes?
Mathematical prior: the step depends on z only through z mod p (kick) and divisibility by p (contraction), so the orbit of z is determined by z's p-adic expansion plus its size and angle; factorisation by other Eisenstein primes should be irrelevant except through those residues. The hypothesis says otherwise ("anomalous factorisation -> weird behaviour"). Test both.
Experiments (do all three rules if time permits; at least the first two):
 R1. Family A mod-3 rule (explore.make_rule((2,0),(1,0))), window |a|,|b| <= 150. For each z record: total stopping time T(z) = steps until the orbit first hits the universal 18-cycle; N(z); whether z is an Eisenstein prime; omega(z) = number of distinct Eisenstein prime factors (factor N(z) over Z and lift: for each rational prime q | N(z), q = 1 mod 3 contributes split factors, q = 2 mod 3 inert, 3 -> pi; you can compute omega(z) as the number of distinct Eisenstein primes dividing z — implement carefully or approximate with the number of distinct rational primes dividing N(z), stating which you used); the 3-adic data (z mod 3, z mod 9, z mod 27); the local Eisenstein-prime density around z (count of Eisenstein primes within lattice distance r = 6 of z, minus the expected count ~ (#points)/(log N(z)) * correction — report the raw count and the mean over the window at similar norm).
     Analyses: (i) regress T(z) on log N(z) alone, then add residue-class dummies (z mod 27 classes), then add factorisation variables (isprime, omega, local prime density): report R^2 gains and the partial correlations of the factorisation variables with the residuals, with bootstrap CIs. (ii) Matched comparison: for norm bins, compare the T distribution of Eisenstein primes vs composites (KS distance, mean difference, CI), and SEPARATELY within each residue class mod 3 (since primes other than pi are never 0 mod 3 — this is the confound to handle; compare primes against composites that are also coprime to 3 and to 2 if the rule involves 2). (iii) Same for local prime density: T vs local density residualised on norm and residue class.
 R2. Resonance rule p = 31 (Prime("p31",(6,1)), mu = conj = (5,-1)... compute conj(rep) = (a-b, -b)), window |a|,|b| <= 60: fate = which cycle class the orbit lands in, and time to land. Test whether isprime / omega / local prime density predict fate or landing time beyond z mod 31 and z mod 31^2 and N(z). Use a permutation test for 'fate depends on isprime' (chi-square of fate x isprime, against permutations within residue classes).
 R3 (optional). A non-resonant rule with several cycles (e.g. p = 13, N(mu) = 16) — same as R2.
Report effect sizes with CIs. If the factorisation variables add nothing beyond residues and norm, say so plainly (that is the expected answer and it is a real result). If anything is non-null beyond the controls, describe exactly the test and consider confounders (norm, residue classes, window edge) before labelling it suggestive. Save script(s) and one figure (T vs norm colour-coded prime/composite, plus residual vs local prime density).` },

  { key: 'across-family', prompt: `${CONTEXT}
YOUR PROBE: across the prime-indexed family of resonance rules, is the behaviour MORE REGULAR than it would be if primes were randomly placed? This is the hex form of 'Collatz behaves because primes are well distributed'.
The family: for each split prime p, the resonance rule (mu = pbar) has a cycle-class count that is (to ~1.3x) a function c(theta6(p)) given by the tongue model (hecke_bias.model_count), and theta6 over primes is equidistributed with SUB-random fluctuations. Hypothesis in testable form: the sequence of counts over primes in norm order is smoother/less anomalous than for iid uniform angles, and the excess regularity is of the size GRH predicts for Hecke character sums.
Experiments:
 E1. Compute theta6 for all split primes with norm <= 400000 (hecke_bias.py has primes_upto, rep, theta6; ~16900 primes) and the model counts c_i = model_count(theta6_i). Block statistics: for block length B in {25, 50, 100, 200}, compute the variance across blocks of the block-mean count, for the primes in norm order, and compare with (a) iid uniform angles (bootstrap 300 samples), (b) the SAME prime angles randomly permuted (this isolates ORDER effects from distribution effects). Report the variance ratios with CIs. Interpretation guide: ratio < 1 vs iid but ~1 vs permuted means the angle SET is low-discrepancy but order carries nothing; ratio < 1 vs permuted means consecutive primes' angles are anti-correlated.
 E2. Pair statistics of consecutive prime angles: nearest-neighbour spacing distribution of {theta6_i} (after sorting all angles: compare to Poisson exp(-s)), and the lag-1, lag-2 autocorrelation of the sequence theta6_i in norm order (and of c_i). Also the 2-point correlation of angles of primes with nearby norms (|N(p) - N(p')| small): are angles of 'neighbouring' primes repulsive, attractive, or independent? Bootstrap CIs.
 E3. 'Out-of-place' primes: define a prime as out of place if its angle falls where the running empirical distribution of earlier primes is locally deficient (e.g. the local density of previous angles within +-0.02 is below 60% of uniform). Do out-of-place primes have systematically different model counts than in-place ones at the same proximity? (Expected: no, because count is a function of theta6 alone; say so if confirmed. But check whether out-of-place primes are MORE often in tongues — that would be a real structural statement about how the primes fill the circle.)
 E4. Reality check on the 59 primes with actual computed counts (resonance3.jsonl): compute the same block variance (blocks of ~10 in norm order) of observed counts vs permutations of those 59 counts; small n, so report as suggestive at most.
 E5. Tie to GRH scale: show how the block-variance reduction vs iid depends on N (growing with log N as 1/sqrt(log x) suppression predicts, or flat?). One figure: block-mean counts over primes vs iid band; variance ratios vs B; spacing histogram vs Poisson.
Also state clearly what this does and does not say about the hypothesis: the family's regularity is a statement about how prime angles are distributed (Hecke, GRH), and the dynamics enters only as the test function c(theta6). Save scripts and the figure.` },
]

phase('Probe')
log('Launching hex-locality probes: within-rule factorisation dependence; across-family regularity over primes')

const results = await pipeline(
  PROBES,
  p => agent(p.prompt, { label: `probe:${p.key}`, phase: 'Probe', schema: PROBE_SCHEMA }),
  async (res, p) => {
    if (!res) return { key: p.key, result: null, verdicts: [] }
    const top = (res.findings || []).filter(f => f.status === 'established' || f.status === 'suggestive').slice(0, 2)
    const verdicts = await parallel(top.flatMap((f, i) => [
      () => agent(`${CONTEXT}
You are a skeptical verifier. A probe ("${p.key}") reported this finding:
CLAIM: ${f.claim}
EVIDENCE: ${f.evidence}
STATUS CLAIMED: ${f.status}. NOVELTY CLAIMED: ${f.novelty}.
Artifacts: ${(res.artifacts || []).join(', ') || 'none listed'}.
Your lens: CORRECTNESS. Try to refute it. Read and re-run its code; check confounders (norm, residue class, window edges), the bootstrap/permutation implementation, selection effects, and whether the numbers justify the status. Default to refuted=true if you cannot confirm. Return the strongest version of the claim that survives.`, { label: `verify:${p.key}:${i}:correctness`, phase: 'Verify', schema: VERDICT_SCHEMA }),
      () => agent(`${CONTEXT}
You are a skeptical verifier. A probe ("${p.key}") reported this finding:
CLAIM: ${f.claim}
EVIDENCE: ${f.evidence}
STATUS CLAIMED: ${f.status}. NOVELTY CLAIMED: ${f.novelty}.
Your lens: FRAMING AND NOVELTY. Is the claim overstated (correlation vs mechanism; 'because' vs 'consistent with')? Is it already known (Hecke equidistribution and its error terms; low-discrepancy of prime angles; Kubilius / Duke / Harman-Lewis on angles of Gaussian/Eisenstein primes; the 2,3-locality of Collatz-type maps)? Use WebSearch where useful. Default to refuted=true for any overclaim. Return the strongest honest version with correct attribution.`, { label: `verify:${p.key}:${i}:novelty`, phase: 'Verify', schema: VERDICT_SCHEMA }),
    ]))
    return { key: p.key, result: res, verdicts: top.map((f, i) => ({ finding: f, correctness: verdicts[2 * i], novelty: verdicts[2 * i + 1] })) }
  },
)

return { raw: results.filter(Boolean) }