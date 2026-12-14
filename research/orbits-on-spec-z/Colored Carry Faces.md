---
tags: [eisenstein, pleccative, colored-carry, cycles, polarity, inverse-fibers]
status: proved-on-paper-and-reproduced-finite-computation
created: 2026-12-13
---

# Colored Carry Faces (S24)

Follow-up to S23, using exactly the same Eisenstein unit-correction extension. The objective is a sign-sensitive route to the scalar no-cycle problem and an assessment of whether off-axis lifts help with convergence. No claim of mathematical priority. No proof of Collatz.

## 1. Two-color projection and triangular cycle certificate

Let w be a binary word of length k with s>0 odd positions j_0<...<j_(s-1). Put h_i=3^(s-1-i)*2^j_i, H=sum h_i, D=2^k-3^s. The colored version assigns a unit 1, omega or omega^2 to each h_i. Partition H into the three nonnegative sums A,B,C. The total carry is

    A + B omega + C omega^2 = (A-C)+(B-C)omega.

The formal periodic point is z=((A-C)+(B-C)omega)/D. It lies in the triangle with vertices H/D, (H/D)omega, (H/D)omega^2. Barycentric coordinates are A/H, B/H, C/H. The triangle rotates 180 degrees if D<0. Integer-lattice membership is exactly A=B=C mod |D|. It also certifies the actual colored word: reduce D z=carry modulo 2 to recover the first correction, then cancel that step and induct, as in PoSW.certificate. More explicitly the affine equality 3^s z+carry=2^k y determines the first correction modulo 2 because 3 is a unit there, and all later carry terms vanish modulo 2. The resulting point and reduced word satisfy the analogous equality. No extra admissibility assumption.

On any triangle edge at least one of the three sums is zero. Therefore all three sums must be divisible by D, so H is divisible by D. Conversely, if D|H, the three vertices are integer points and scalar cycles. A proper nonempty subset of weights with sum divisible by D is exactly the condition for an additional two-color cycle using those weights and their complement. This is an elementary subset-sum refinement of the scalar cycle condition; not a proof that no scalar cycles exist.

If a trajectory uses only colors 1 and omega (plus halvings), the projection pi(a+b omega)=a+b obeys ordinary Terras iteration: on the even branch both coordinates are even; on the two allowed odd branches exactly one is odd. The other pair choices are rotations of this projection. At the missing third color both coordinates are odd and the projection does not commute with T. A two-color cycle projects to H/D, a scalar cycle of either sign. In particular when D>0 a two-color cycle would furnish a positive periodic point; it need not be nontrivial without checking the scalar projected period/point.

## 2. Exact census

Enumerated all marked colored words for the cells below, and independently iterated every integral candidate to verify its colored itinerary and return. Counts are marked periodic points/words, not primitive cycles. Reproduced exactly by rerunning s24_color_faces.py.

| k | s | D | one color | two colors | three colors |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | -1 | 3 | 0 | 0 |
| 2 | 1 | 1 | 6 | 0 | 0 |
| 3 | 2 | -1 | 9 | 18 | 0 |
| 5 | 3 | 5 | 0 | 0 | 0 |
| 8 | 5 | 13 | 0 | 0 | 96 |
| 11 | 7 | -139 | 33 | 0 | 0 |

The 8,5 cell has 48 positive-polarity and 48 negative-polarity marked points. In particular cubic positivity by itself cannot provide strict contraction over the entire positive sectors. For fixed word 11101010 (odd positions 0,1,2,4,6), weights [81,54,36,48,64], H=283, D=13. Its six actual points are (5,2),(3,-2),(2,5),(-2,3),(-3,-5),(-5,-3); all are interior. For word 110, weights [3,2], H=5, D=-1: all nine color assignments are integral, three vertices and six edge points; projections to the associated two-color bases give scalar point -5. For the scalar 1 -> 2 -> 1 word 10, H=D=1, only the three vertices occur.

## 3. Finite split-lift theorem and obstruction

To lift a positive integer n to the cone between 1 and omega, write n=a+b with both positive integers. Fix its first k scalar steps and weights h_i, A0=3^s. A two-color lift corresponds to a subset S of the odd positions assigned to coordinate a. It exists exactly if

    a = -A0^(-1) sum_(i in S) h_i mod 2^k,
    1 <= a <= n-1.

The affine certificate proves sufficiency: both endpoint coordinates are integral because their sum is the integral scalar endpoint, hence the full forced colored word holds. Necessity is the same identity. Distinct subsets give distinct residues, since at the first position where subsets differ the weight has strictly smaller 2-adic valuation than every later term. Thus 2^s of the 2^k possible residues admit a two-color lift; this is a density of residues, NOT a guarantee that the finite interval [1,n-1] contains one. Endpoints a=0,n always lift but are just the original scalar ray.

Equivalently the live a-coordinates update to (3a+(a mod 2))/2 on a scalar odd step, and to a/2 only for even a on a scalar even step. When a scalar even step finds both coordinates odd, the third color is forced and the split dies. Positive coordinates cannot hit zero by the axis invariance in S23.

Verified exact subset-residue correspondence for all k<=8, all n mod 2^k and all a mod 2^k (87380 checks). Direct split computation for 2<=n<=1000: 21 lose all positive splits before first drop, 10 at first drop, 968 after first drop. No censored results within 200 steps for that range. In particular n=27: starts with 26 splits, 2 remain at step 24 (scalar value 668), none at step 25 (334), first scalar drop at step 59 (23). For n=31 the corresponding steps are 23 and 56. This disproves the tempting universal positive-split-until-drop assertion.

## 4. Implications and limits

A successful scalar no-cycle proof could be phrased as excluding nontrivial lattice points at the vertices of all D>0 carry triangles. But this is precisely D not dividing H for nontrivial scalar words, the existing divisibility obstruction; the triangle is an informative geometric formulation, not an improvement of the theorem. Interior points can occur with D>0 and positive polarity without a scalar cycle. The two-color lift has an exact finite residue formula but its extinction can precede descent, so no straightforward lift-based induction follows. A useful future target would be a uniform bound on extremal, one-color carries (or subset-sum residues) that depends on the forward real height, rather than merely a polarity label. The direct off-axis merger obstruction from S23 remains.

Lean formalization not attempted in this pass; existing certificate theorem is the natural basis for the two-color argument. All proofs above are on paper, finite experiment is exact Python. Reproduce: python research/orbits-on-spec-z/scripts/s24_color_faces.py.
