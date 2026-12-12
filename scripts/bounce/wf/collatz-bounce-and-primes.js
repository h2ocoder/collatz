export const meta = {
  name: 'collatz-bounce-and-primes',
  description: 'Six independent probes of the bouncy-ball (rotation) picture and the primes/RH link, adversarially verified, then synthesized',
  phases: [
    { title: 'Probe', detail: 'six independent investigations with code' },
    { title: 'Verify', detail: 'two skeptics per top finding' },
    { title: 'Synthesize', detail: 'one report: new / known / threads' },
  ],
}

const CONTEXT = `
You are one investigator in a research fan-out on the Collatz problem. Work in the repo at /c/repos/collatz (Windows; use Git Bash paths). Run Python with:
  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 <script>
(numpy, matplotlib, mpmath, pandas available). Write any new scripts under /c/repos/collatz/scripts/bounce/ (create the directory if needed), each with a header docstring saying what it does; save figures as PNG in the same directory. Use matplotlib.use("Agg").

Read first (skim, 2-3 minutes): /c/repos/collatz/scripts/eisenstein_rules/README.md — the full record of the last three days of work. Key established facts you may rely on without re-deriving:
- Collatz-type rules on the Eisenstein integers Z[w]: divide by a prime p when possible, else z -> mu*z + c(z) with c the smallest representative of -mu*z mod the modulus. Critical multiplier norm = N(m) * prod_{p|m} N(p)^{1/(N(p)-1)} (Moller 1978 / Matthews-Watts 1984 heuristic, confirmed on 96 moduli to 1.2%).
- Resonance: when N(mu) = N(p) the step on coprime z is z -> (mu/p) z + c/p, a rotation by angle theta = arg(mu/p)/2pi plus a bounded kick. The six associates of mu induce the same map on Z[w]/units; the intrinsic rotation number is theta6 = {6 theta}. Periods of cycles follow the continued fraction of theta6 (resonance tongues at theta6 near h/q give period-q cycles). Cycle count across 59 primes is a Diophantine property of theta6 (R^2 0.70 vs 0.14 for prime size). A zero-parameter 'tongue model' predicts counts to ~1.3x: sum_e (1-exp(-R^2 d_e^2/(e kappa^2)))/(6 e d_e^2), d_e = 2 sin(pi ||e theta6||/6).
- Hecke equidistribution: theta6 of split primes is equidistributed (verified to 16892 primes); the prime angle sums are SUB-random (|S_m|/sqrt(N) ~0.14-0.6 vs 0.886 iid), GRH-consistent; the resonance-count mean over primes converges to the uniform expectation from below. Zero heights are not resolvable in the range tested.
- Physics: the triangular-lattice Hofstadter problem shares the mathematics (flux = rotation number; rational flux -> q Landau subbands) but NOT the mechanism; an electron does not run Collatz. Hex quantum kicked rotor: textbook resonances at rationals, primes nothing special.
- Integer Collatz facts from this repo's earlier work (docs/ and memory): the Collatz transfer operator has Poisson spectral statistics, NOT GUE (so Collatz is not a Hilbert-Polya system); the 'slow' dropping sets occur at s = 5, 17, 29, 41, 53 where s*log2(3) is nearly an integer (convergents of log2 3); bits destroyed per drop = 1 - {s log2 3}.
- Prior art already catalogued: Moller, Matthews-Watts, Leigh, Venturini, Joseph 1998 (Z[i]), Kucinski 2000, Kionke 2017 (divergent cones in number rings), Siegel 2021-26 (p-Hydra maps), Carnielli 2015, Lagarias' annotated bibliographies, Steiner 1977 (no 1-cycles via Baker), Simons & de Weger (m-cycles).

Culture of this project: never overclaim. Every number you report must come from code you ran in this session (or a citation you actually found). Label each finding one of: established (reproducible computation or proof), suggestive (pattern without mechanism or with small n), open, refuted. Name prior art whenever a result is known. Watch for measurement artifacts (this project has been bitten by restart bias in budgets, non-symmetric grids, and a gauge sign error — check your numbers are even allowed before interpreting them). Prefer small, decisive experiments over sprawling ones. Your final output is data for an orchestrator, not prose for a human.
`

const PROBE_SCHEMA = {
  type: 'object',
  properties: {
    summary: { type: 'string', description: '3-6 sentences: what you did and the headline result' },
    findings: { type: 'array', items: { type: 'object', properties: {
      claim: { type: 'string' }, evidence: { type: 'string', description: 'numbers, file paths, citations' },
      status: { type: 'string', enum: ['established', 'suggestive', 'open', 'refuted'] },
      novelty: { type: 'string', description: 'known (cite) / new / unclear' },
    }, required: ['claim', 'evidence', 'status', 'novelty'] } },
    artifacts: { type: 'array', items: { type: 'string' }, description: 'paths of scripts and figures you created' },
    threads: { type: 'array', items: { type: 'string' }, description: 'concrete next experiments or proofs, each one sentence with a yield guess' },
    caveats: { type: 'string' },
  },
  required: ['summary', 'findings', 'artifacts', 'threads', 'caveats'],
}

const VERDICT_SCHEMA = {
  type: 'object',
  properties: {
    refuted: { type: 'boolean' }, confidence: { type: 'number', description: '0-1' },
    reasoning: { type: 'string' }, corrected_claim: { type: 'string', description: 'the strongest version of the claim that survives, or empty' },
  },
  required: ['refuted', 'confidence', 'reasoning', 'corrected_claim'],
}

const PROBES = [
  { key: 'syracuse-rotation', prompt: `${CONTEXT}
YOUR PROBE: integer Collatz as a perturbed rotation ("the bouncy ball").
The user's intuition: Collatz is like bouncing a ball into a corner and asking what angle of incidence makes it come back. Make this precise and test it.
1. Syracuse map S(n) = (3n+1)/2^k on odd n. On the circle x = log2(n) mod 1, show numerically that S acts as rotation by log2(3) plus a kick log2(1 + 1/(3n)) - i.e. x -> x + log2 3 + eps(n) mod 1 with eps ~ 1/(3n ln 2). Measure the kick distribution vs n over odd n < 10^6 (mean, rms, scaling exponent). Compare directly with the Eisenstein resonance map in the README (rotation by theta6, kick O(1/|z|)): same structure? Where do they differ (drift: Collatz has net log2(3/4) < 0 per step in the 'expected' sense; the Eisenstein resonance has zero drift)?
2. Continued fraction of log2 3 = [1;1,1,2,2,3,1,5,2,23,2,2,1,1,55,...]: compute it (mpmath), list convergents p/q and verify that the repo's 'slow sets' s = 5, 17, 29, 41, 53 and the classical cycle-length theory (a Collatz cycle with s odd steps and k halvings needs 2^k ~ 3^s, i.e. k/s a convergent of log2 3) fit. Verify the trivial cycle 1 -> 4 -> 2 -> 1 is the convergent 2/1. State the bounce-back condition exactly.
3. The sharp version: what makes 3x+1 different from the Eisenstein resonance rules that have hundreds of cycles? Candidates: (a) rotation number log2 3 is badly approximable in the relevant range (compute its Diophantine proximity max_q 1/(q^2 ||q log2 3||) for q<=30 and compare to the 59 primes' theta6 proximities in scripts/eisenstein_rules/resonance3.jsonl); (b) nonzero drift pushes orbits to small n where kicks are O(1); (c) Baker-type bounds (Steiner 1977, Simons-de Weger 2005) exclude cycles with few 'circuits'. Say which is doing the work and support it with a computation where possible: e.g. run the tongue-model formula with theta = {log2 3} (one circle, no 6-fold symmetry: replace 2 sin(pi||e theta||/6) by 2 sin(pi ||e theta||)) and report the predicted 'cycle count' — then explain the mismatch with reality (1 positive cycle) as drift.
4. Produce one figure: Syracuse orbit on the log-circle as a helix (cumulative rotation vs step), with the pure rotation by log2 3 overlaid, for a few starting n.
Report findings with status labels; cite Lagarias 1985 / Steiner / Simons-de Weger where relevant; flag what is new (probably only the explicit bridge to the Eisenstein resonance) vs classical.` },

  { key: 'qx1-tongues', prompt: `${CONTEXT}
YOUR PROBE: does the resonance-tongue picture predict cycle richness of integer qx+1 maps?
Consider T_q(n) = n/2 if n even, (q n + 1)/2 if n odd, for odd q = 3, 5, 7, ..., 61 (and also the 'accelerated' form dividing out all 2s). For each q: enumerate cycles reachable from |n| <= 20000 (both signs), with a divergence cap (|n| > 10^12 or 10^4 steps => divergent), and record: number of distinct cycles (positive, negative, total), their lengths (odd steps s and halvings k), min |n|, and the fraction of starts that diverge.
Then test the resonance picture: the rotation number is theta_q = {log2 q} (fractional part). Compute its Diophantine proximity P(q) = max_{1<=d<=30} 1/(d^2 ||d theta_q||) and its continued fraction. Hypotheses to test: (H1) number of cycles correlates with P(q) (log-log corr); (H2) cycle (s,k) pairs satisfy k/s ~ convergents of log2 q (check each found cycle: is k/s a convergent or intermediate fraction of log2 q? report the fraction); (H3) 5x+1 (theta ~ 0.322 near 1/3) is tongue-like: do its cycles have s multiple of 3? Compare with 3x+1 (theta = 0.585). Control: correlate cycle count with q itself and with the drift log2(q/4).
Important caveats to handle: for q >= 5 almost all orbits diverge, so the window-based cycle count depends on the window; report both the raw count and the count of cycles with min|n| <= 1000 to reduce window dependence. Known data to sanity check: 3x+1 has positive cycle {1,2} and negative cycles through -1, -5, -17; 5x+1 has positive cycles through 1, 13, 17 (lengths?). Cite Lagarias 1985 sec on 5x+1, Matthews' generalized 3x+1 pages (numbertheory.org/keith), and Franco-Pomerance / Belaga-Mignotte on qx+1 if you can find them via web search.
Produce a figure: cycle count vs P(q) with q labelled, and a second panel of theta_q on [0,1) with cycle counts as marker size.` },

  { key: 'prime-locality', prompt: `${CONTEXT}
YOUR PROBE: test the hypothesis that Collatz behaves anomalously near 'out-of-place' primes.
The user's intuition: if a prime were out of place, Collatz would act weird in its locality, so Collatz's good behaviour may be tied to the distribution of primes (and hence RH). The mathematical prior: the Collatz trajectory of n depends on n only through its 2-adic and 3-adic structure plus the +1, not on n's factorisation by other primes. Test this empirically and fairly.
1. For windows [x, x+W) with x up to 10^7 and W = 10^4 (so ~1000 windows), compute Collatz statistics per window: mean total stopping time, mean stopping time (first drop below start), max excursion ratio, fraction of n with total stopping time above the global 95th percentile. Compute prime statistics per window: pi(x+W) - pi(x) minus the expected W/ln(x) (a local prime-density deviation), and the deviation of Chebyshev psi. Compute correlations (Pearson and Spearman) between each Collatz statistic and each prime statistic, with bootstrap 95% CIs. Also test at lags (prime deviation in the previous/next window) and at larger scale (W = 10^5).
2. Controls: (a) correlate the same Collatz statistics with window-level 2-adic/3-adic quantities (e.g. mean v_2(n+1), fraction of n = 3 mod 4, mean of n mod 2^k patterns) — these SHOULD correlate strongly; (b) correlate with a shuffled prime-deviation series (should be null); (c) correlate prime deviation with a pseudo-random function of n with the same distribution as stopping time (null).
3. The one place a genuine link could hide: Collatz statistics for n = p prime vs n composite with the same size. Compare the stopping-time distribution of primes vs all odd n in [10^6, 10^7]; report the KS distance and the mean difference with CI. (Expectation: tiny difference driven only by primes being odd and coprime to 3.) Also compare primes p = 1 mod 3 vs p = 2 mod 3 (this IS a 3-adic quantity, so a difference is expected — say so).
Report effect sizes honestly. If everything is null, say so plainly and explain why in one paragraph (2-adic/3-adic locality). If anything is non-null beyond the controls, flag it as suggestive and describe exactly the test. Save the script and a figure (scatter of Collatz stat vs prime deviation, with the control alongside).` },

  { key: 'rh-literature', prompt: `${CONTEXT}
YOUR PROBE: a sober audit of claimed links between the Collatz problem and the Riemann Hypothesis / zeta / L-functions.
Use WebSearch and WebFetch. Classify each item you find as: RIGOROUS (a proved theorem connecting them), HEURISTIC (a genuine analogy or a conditional result, e.g. uses GRH as a hypothesis), or UNSUPPORTED (claims without proof, typically arXiv GM or blogs). Items to look for and assess: (1) Berg & Meinardus 1994/1995 functional-equation reformulation of Collatz on the unit disk (and its relation, if any, to zeta); (2) 'Collatz Dirichlet series' or 'Collatz zeta function' constructions (Lagarias? others); (3) Tao 2019 'almost all orbits attain almost bounded values' — uses no zeta; confirm; (4) Steiner 1977 and Simons-de Weger 2005: Baker's theorem (linear forms in logarithms) excludes m-cycles — this is transcendence theory, not zeta; (5) Bost-Connes / Connes-Consani style adelic dynamics and any paper relating Collatz to the Riemann zeta via adeles or Hecke operators; (6) any serious work on Hecke angle equidistribution (Hecke 1920; Kubilius; Harman-Lewis; Duke) that gives explicit error terms — relevant because our resonance statistics inherit them; (7) 'Collatz and random matrix theory' / spectral statistics; (8) Lagarias' annotated bibliographies entries mentioning zeta, Riemann, L-function, Dirichlet series.
For each: author, year, venue, one-sentence content, classification, and whether it bears on our finding (that the Eisenstein-lattice resonance statistics over primes are governed by Hecke L-functions, with GRH-size fluctuations). Also answer: is there ANY rigorous result in which RH (or GRH) is a hypothesis or conclusion in a statement about the 3x+1 map on the integers? If none, say so explicitly. Finally, give your own assessment of the user's hypothesis 'Collatz avoids loops because primes are well distributed': what, if anything, in the literature supports or undermines a logical dependence in either direction. Do not run code unless needed. Return structured findings; put the catalogue in the evidence fields.` },

  { key: 'baker-hex', prompt: `${CONTEXT}
YOUR PROBE: Steiner's theorem on the hex lattice — can linear forms in logarithms bound far-out cycles of the Eisenstein rules?
Setting (see README 'Cycle structure' and 'Resonance'): a cycle of the rule with modulus p (single split prime) and multiplier mu has e expansions and k divisions; on the cycle, exactly N(z_e)/N(z_0)... closes, so e*log N(mu) - k*log N(p) = -sum over expansions of log|1 + c_j/(mu z_j)|^2 =: -r, with |r| <= e * C/sqrt(minN) for an explicit C (|c| <= |p|/sqrt3, so |c/(mu z)| <= |p|/(sqrt3 |mu| |z|)). Hence Lambda := |e log N(mu) - k log N(p)| <= 2e|p|/(sqrt3 |mu| sqrt(minN)) (first order). Off resonance (N(mu) != N(p)) Lambda is a nonzero linear form in two logarithms of algebraic (here rational integer) numbers, and Baker-Wustholz / Laurent-Mignotte-Nesterenko give Lambda >= exp(-C' log(max(e,k)) ) with explicit C'. Combining: a cycle with minimum norm minN and e expansions must satisfy sqrt(minN) <= 2e|p|/(sqrt3|mu|) * exp(C' log e). This is the hex analogue of Steiner 1977 / Simons-de Weger.
Tasks: (1) Work out the explicit inequality with a quotable Baker-type constant (use Laurent-Mignotte-Nesterenko 1995 for two logarithms; state the constant you use and where it comes from; if you cannot pin a constant, give the shape and say so). (2) Check it against data: the scripts in scripts/eisenstein_rules/ (cycles.py, sweep_cycles) can enumerate cycles for a modulus and multiplier; for several non-resonant (mu, p) pairs with cycles (e.g. p7 with N(mu)=9,13,16; p13 with N(mu)=16,19,21; p19 with 25,28,39; p31 with 37,39,43,49,52), compute for every cycle: e, k, minN, Lambda = |e log N(mu) - k log N(p)|, and the first-order bound 2e|p|/(sqrt3|mu|sqrt(minN)); verify Lambda <= bound holds for all (it must, up to the first-order approximation — if it fails, find out why); report the ratio distribution. Also check whether k/e is a convergent of log N(mu)/log N(p) for each cycle (the README reports 56/72 — reproduce or correct). (3) Say what the Baker route can and cannot prove here: it bounds cycles with a given number of 'circuits' (sign changes/blocks), as in Simons-de Weger, not all cycles; explain in two paragraphs what an actual theorem would state for the hex rules and what the obstacle is. (4) At resonance N(mu)=N(p), Lambda = (e-k) log N(p) is either 0 (e=k, the balanced cycles we see) or >= log N(p): confirm from the data that ALL resonance cycles have e = k and explain why Baker is irrelevant there (rotation number is an angle, not a log ratio — the relevant Diophantine theory is of arg(mu/p)/2pi, which is the argument of an algebraic number; mention Baker's theorem for linear forms in logarithms of algebraic numbers covers i*pi*theta too, so a Baker bound DOES exist for ||e theta6|| — state it).
Save the script and a figure (Lambda vs bound, log-log, one marker per cycle).` },

  { key: 'billiards-vivaldi', prompt: `${CONTEXT}
YOUR PROBE: the literal 'bouncy ball' — billiards, discretised rotations, and prior art for the resonance map.
The resonance map z -> rho z + c(z)/p with |rho| = 1 and c(z) a lattice round-off term is a 'discretised rotation' / 'lattice piecewise isometry'. Franco Vivaldi and collaborators studied exactly this class: Lowenstein, Hatjispyros & Vivaldi 1997 'Quasi-periodicity, global stability and scaling in a model of Hamiltonian round-off'; Vivaldi & Vladimirov 2003 'Pseudo-randomness of round-off errors in discretized linear maps'; Bosio & Vivaldi 2000 'Round-off errors and p-adic numbers'; Akiyama, Brunotte, Pethő, Steiner 2006-08 'Periodicity of certain piecewise affine planar maps' (the conjecture that all orbits of x -> round(lambda x) - y type maps are periodic); Reeve-Black & Vivaldi 2013 on near-integrable discretised rotations; also Kouptsov, Lowenstein, Vivaldi 2002 'Quadratic rational rotations of the torus and dual lattice maps'. Use WebSearch/WebFetch to (1) find these and summarise precisely what is known: for which rotation numbers (rational, quadratic irrational, cubic) are all orbits periodic, what is known about the number and distribution of periodic orbits, and whether anything matches our findings (period multiset governed by the continued fraction of the rotation number; count governed by Diophantine proximity; saturation). (2) Decide how our resonance map fits: it is a rotation by an angle that is the argument of an algebraic number (mu/p with N(mu)=N(p), a unit of Q(w) tensored... precisely rho = mu/p is an algebraic number of modulus 1 in Q(w) of degree 2 over Q(w)? — work out its degree and whether rho is a root of unity (it is not, for split p) — and the round-off is the residue-class kick rather than nearest-integer rounding). State clearly which of our resonance results are special cases of known theorems, which are new instances, and which are new. (3) Outer billiards: Schwartz's work on outer billiards on kites and the Penrose kite; outer billiards on lattice polygons (Vivaldi-Shaidenko; Kolodziej; Gutkin-Simanyi) are known to have all orbits periodic — is the hexagon case relevant to our map? (4) The childhood billiard: in a circular or polygonal billiard, when does the ball return? Give the exact statement for the circle (rational rotation number of the chord angle) and for the regular hexagon (rational direction slopes; unfolding to the hex lattice — Veech surfaces), and explain in one paragraph how our tongue primes are the 'return angles'. Also grep the repo (docs/, scripts/) for 'pinball' and 'mirror' to see the earlier mirror-map work and say in two sentences whether it is the same object.
No heavy computation needed; one small verification (compute the degree and minimal polynomial of rho = mu/p for p7 with mpmath/sympy or by hand) is enough. Return structured findings with citations.` },
]

phase('Probe')
log('Launching six probes: Syracuse-as-rotation, qx+1 tongues, prime-locality test, RH literature audit, Baker on the hex lattice, billiards/discretised rotations')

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
Artifacts it created: ${(res.artifacts || []).join(', ') || 'none listed'}.
Your lens: CORRECTNESS. Try to refute the claim. Re-run or inspect its code where artifacts exist (read the scripts, run them, check for measurement artifacts, off-by-one or window effects, wrong normalisations, selection effects). Check whether the numbers support the stated status. Default to refuted=true if you cannot confirm it. Return the strongest version of the claim that survives.`, { label: `verify:${p.key}:${i}:correctness`, phase: 'Verify', schema: VERDICT_SCHEMA }),
      () => agent(`${CONTEXT}
You are a skeptical verifier. A probe ("${p.key}") reported this finding:
CLAIM: ${f.claim}
EVIDENCE: ${f.evidence}
STATUS CLAIMED: ${f.status}. NOVELTY CLAIMED: ${f.novelty}.
Your lens: NOVELTY AND FRAMING. Is this already known (search the literature with WebSearch; check the prior-art sections of scripts/eisenstein_rules/README.md)? Is the claim overstated relative to the evidence (e.g. 'explains' when it is 'correlates with', 'proves' when it is 'is consistent with')? Is the novelty label right? Default to refuted=true for any overclaim. Return the strongest honest version of the claim with the correct attribution.`, { label: `verify:${p.key}:${i}:novelty`, phase: 'Verify', schema: VERDICT_SCHEMA }),
    ]))
    return { key: p.key, result: res, verdicts: top.map((f, i) => ({ finding: f, correctness: verdicts[2 * i], novelty: verdicts[2 * i + 1] })) }
  },
)

const done = results.filter(Boolean)
log(`Probes complete: ${done.filter(r => r.result).length}/6 returned; synthesizing`)

phase('Synthesize')
const report = await agent(`${CONTEXT}
You are the synthesizer. Below are the structured results of six probes and the verdicts of two skeptics (correctness, novelty) on each probe's top findings. Write the final report as Markdown for the project lead, who is a mathematically literate non-specialist with two long-held intuitions: (1) Collatz feels like a bouncing ball and the question of which angle of incidence brings the ball back; (2) Collatz's good behaviour might be tied to the distribution of primes and hence to the Riemann Hypothesis.
Structure:
# Headline (5 sentences max)
# What is new (only findings that survived both skeptics; for each: the claim in one sentence, the evidence in one sentence, status, and what makes it new)
# What is classical (findings that turned out known, with the correct attribution — this section is as important as the previous)
# Where the two intuitions stand (one subsection each: what the probes established, what they refuted, what remains open; be direct about the prime-locality null result if it is null)
# Threads to pull (ranked list of 6-10 concrete next steps, each with: what to do, why it could matter, yield guess high/medium/low, cost)
# Corrections and caveats (anything a skeptic downgraded, measurement caveats)
Rules: do not restate the README's earlier results except where needed for context; quote numbers only from the probe outputs; where skeptics disagreed with a probe, follow the skeptics unless their reasoning is visibly wrong, and say so; keep the whole report under 1800 words; plain language; no emoji.

PROBE RESULTS AND VERDICTS (JSON):
${JSON.stringify(done, null, 1).slice(0, 180000)}
`, { label: 'synthesize', phase: 'Synthesize' })

return { report, raw: done }