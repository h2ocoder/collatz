---
tags: [spec-z, eisenstein, pleccative, polarity, inverse-fibers]
status: proved-on-paper-and-finite-checks
created: 2026-12-13
---

# Three-Sign Polarity (S23)

Follow-up to [S22](./Intersecting%20Inverse%20Fibers.md) and [Pleccative Numbers](../../docs/Explorations/Pleccative%20Numbers.md). The latter already considered the nonassociative internet arithmetic and the associative Eisenstein extension, including the edge/diagonal pair rule and mixed-sign cycles. We keep the exact same Eisenstein map, not a newly chosen map. The question here is whether it supplies a polarity discriminator for lower inverse fibers.

**Verdict:** yes, an exact cubic, one-way sector polarity; no, a direct off-axis lower-path bridge cannot strengthen the original scalar sieve. These are elementary derivations, not claimed new in the literature. Neither proves Collatz.

## 1. Six oriented rays, not three replacements for ordinary sign

Let omega^2+omega+1=0. In Z[omega], the cube roots 1, omega, omega^2 represent three directions; their opposites are distinct. The units form a cyclic group of order six. The cube of a unit is +1 on the original three directions and -1 on their opposites. There is no nontrivial homomorphism from the usual sign group of order two to the cube roots of unity: the image of -1 would have order dividing both two and three.

Use the existing unit-correction extension: halve z if z=0 mod 2, otherwise take (3z+u)/2 where u is the unique member of {1,omega,omega^2} congruent to z mod 2. This exists because Z[omega]/2=F4. In coordinates z=a+b*omega:

    even,even : (a/2,b/2)
    odd,even  : ((3a+1)/2,3b/2)
    even,odd  : (3a/2,(3b+1)/2)
    odd,odd   : ((3a-1)/2,(3b-1)/2)

All divisions are exact. The map commutes with multiplication by omega and with conjugation, not with negation. On z=n*u with n>0 and u a cube root, it is 3n+1 in the shortened convention; on z=-n*u it is 3n-1 on magnitude.

## 2. Cubic polarity (proved here)

Define the integer cubic

    P(a,b) = (2a-b)(a-2b)(a+b) = 2 Re(z^3).

It is invariant under multiplying z by omega, and changes sign under z -> -z. On the ordinary real axis, P(n,0)=2n^3. It labels three alternating 60-degree positive and negative sectors separated by the neutral lines 2a=b, a=2b, a=-b. Those lines bisect the angles between adjacent plus and mirror rays.

**Strict polarity is preserved.** Each linear factor L in {2a-b,a-2b,a+b} has L(Tz)=L(z)/2 on the even branch and L(Tz)=(3L(z)+L(u))/2 on an odd branch. For all three possible units, |L(u)|<=2. Thus L(z)>0 implies L(Tz)>0, since 3L(z)+L(u)>=1; similarly L(z)<0 implies L(Tz)<0. Consequently P>0 stays positive and P<0 stays negative.

**Every nonzero neutral point eventually becomes negative.** Rotation permutes the neutral lines, so it suffices to take z=2b+b*omega, b nonzero. While b is even, halving stays neutral. When b is odd the update is (a',b')=(3b,(3b+1)/2); the three factors become (9b-1)/2, -1, (9b+1)/2. Their product is -(81b^2-1)/4 < 0 for either sign of b. Hence the point enters the negative sector in v_2(b)+1 steps. The origin is fixed. In particular the positive sector is completely invariant, and every nonzero neutral point lies in the eventual negative sector. For the opposite-correction extension z -> -T(-z), the neutral exit is positive instead.

This is an exact sign-sensitive discriminator, not a norm contraction. It gives a way to test proposed Lyapunov functions against the correct orientation, but does not by itself bound any scalar trajectory. On the real axis it is simply the sign of n in cubic form.

## 3. A no-bridge theorem for lower inverse fibers

The three real lines through the units are completely invariant. To see this, take the linear coordinates a, b, a-b. The correction changes each by at most 1, so a nonzero coordinate keeps its sign. If the coordinate is zero, its correction is zero as well, by the parity table (if a=b they have the same parity and the chosen corrections to them coincide). Thus the full sign triple (sgn a,sgn b,sgn(a-b)) is invariant.

In particular, any point whose forward orbit meets a real integer was real to begin with. One can also see the one-step inverse obstruction directly: odd predecessors of a real y have the form (2y-u)/3. If u=omega or omega^2, the coefficient of omega is +/-1/3, so the predecessor is not an Eisenstein integer. The only allowed unit is 1. Even predecessors are 2y and real. Rotation gives the other axes.

**Consequence for S22:** lifting the lower-path sieve to this lattice does not introduce any genuine off-axis integer witness for a real endpoint. Negative-ray points cannot be smaller positive representatives either. Any proof using this extension would need an indirect bound on boundary dynamics, not an actual merger through a third direction.

## 4. Transverse lifts and colored carry

For each scalar starting integer n and length k, lift z=n+2^k*omega. Its first k corrections are the same as those of n, and for each 0<=i<=k,

    T_E^i(z)=T^i(n)+3^(odds i n)*2^(k-i)*omega.

Proof by induction: the second coordinate is even at every step before k, so the chosen correction depends only on the parity of the scalar coordinate. This provides an exact finite-prefix thickening into the two-dimensional lattice. It adds no independent information about scalar positivity or stopping during that prefix.

For a colored word with nonzero unit corrections u_j, total carry is C=sum_j 3^(number of odd steps after j)*2^j*u_j. Its omega component is a signed sum of terms of distinct 2-adic valuations j, with odd coefficients. If any transverse correction occurs, the smallest such j has strictly smaller valuation than every other term and cannot cancel. Hence C is real iff every nonzero correction is 1. For a real periodic point the cycle equation (2^e-3^s)z=C immediately forces the single-color condition. This is another way to isolate the ordinary problem from mixed-color cycles.

## 5. Finite checks

An independently written integer-pair script was run on the one-step sign triple and cubic transition, plus the transverse formula and colored carry property. Results:

- 40,401 lattice points in [-100,100]^2: the sign triple never changes.
- Cubic sign transition counts: + to + 20,000; - to - 20,000; 0 to 0 201; 0 to - 200; all others 0.
- 7,878 finite lifted steps: all exact.
- 87,380 nonempty colored words of lengths 1 through 8: no transverse carry cancellation.

These checks do not replace the preceding proofs and are not the earlier Claude cycle census (not rerun). The script also includes a direct neutral-exit test; that additional check was added after the initial run. No Lean compiler is present here. The natural formalization is to first prove the elementary integer lemma: if |d|<=2 and 2*y=3*x+d, then x>0 implies y>0 and x<0 implies y<0; then apply it to the three factors, and treat the neutral wall as a separate parity case. Do not label it kernel-verified until compiled.

## 6. Next decision

A plausible next use of this polarity is to look for an archimedean potential that combines the sector, normalized cubic carry, and the 3-adic inverse-fiber divisibility condition. A potential must provide a magnitude bound on the positive rays, not merely distinguish them from the negative rays. The cubic itself grows as n^3 on a ray, so it does not provide such a bound. The no-bridge theorem rules out the simpler plan of using off-axis paths to create additional scalar ancestors.

Sources: existing [Pleccative Numbers](../../docs/Explorations/Pleccative%20Numbers.md); multisign arithmetic background, https://arxiv.org/abs/2512.05421 (not the same as the Eisenstein ring). Reproduce with python research/orbits-on-spec-z/scripts/s23_pleccative_polarity.py.
