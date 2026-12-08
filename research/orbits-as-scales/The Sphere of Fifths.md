---
tags: [music, sphere-of-fifths, analogy, fourier]
status: verified
created: 2026-12-05
---

# The Sphere of Fifths

**Question.** What is [sphereoffifths.com](https://sphereoffifths.com/), and how much of it maps onto Collatz?

**Answer.** It is a picture of every chord and scale at once. Its organising idea, that stacking fifths walks the surface of a ball and that the circle of fifths has a seam, is exactly the structure of the dropping classes. Its coordinates carry over less well than its idea.

## What the site is

One self-contained page, no author named, no physics on it. It places all 4,096 subsets of the twelve pitch classes inside a ball.

- Each note is a unit arrow on the circle of fifths. A set's horizontal position is the sum of its arrows. (This is the fifth Fourier coefficient of the set, the "fifthiness" of Lewin and Quinn.)
- Height is the number of notes: silence at one pole, all twelve at the other.
- **The skin** holds the stacks of fifths: one note, a fifth, three stacked fifths, the pentatonic scale, the hexachord, the major scale, and on to all twelve. The page calls this path "over the skin": *"Silence to all twelve by stacking fifths. Every stop is as key-bound as its size allows."*
- **The axis** holds the keyless sets: the tritone, the augmented triad, the diminished seventh, the whole-tone scale.
- Transposing a set spins it about the axis. A set and its complement sit opposite each other.
- It plays each set in three tunings: equal temperament, Pythagorean (with its wolf fifth), and 5-limit just intonation. And it says: *"The ring has a seam: twelve pure fifths overshoot seven octaves by about a quarter of a semitone."*
- It also notes that a chord is a rhythm: the major scale, with steps 2 2 1 2 2 2 1, is the standard bell pattern.

Seen from the pole the ball is a twelve-fold rosette on concentric rings. That, I think, is what recalls maps of acoustic oscillations.

## What maps exactly

**The path over the skin is a dropping word.** Each odd Collatz step is a fifth up and each even step keeps the note name. So the note names sounded by a dropping class with s odd steps are the stack of s fifths: the site's skin path, stop by stop. Class 4 is the pentatonic stop, class 6 the major scale, class 11 all twelve. See [[Orbits as Melodies, Classes as Scales]].

**The seam is a Collatz cell.** The site closes the circle after twelve fifths, as a piano does. Collatz uses pure fifths and never closes it: after twelve fifths and seven octaves a number is 1.36% larger, the Pythagorean comma. That is the cell (19, 12), and it is the commonest non-zero gap between total stopping times of same-size integers ([[The Comma Comb]]). Where the site has a ring with a seam, Collatz has a spiral, and the dropping classes with the gentlest drops (5, 17, 29, 41 fifths) are the places where the spiral nearly closes.

**A chord is a rhythm, and a parity word is both.** A parity word with k steps and s odd ones is a rhythm of s onsets in k beats and, read as a set, s notes out of k. For the cell (19, 12) the most evenly spread word is the most equal temperament, within 0.7 cents of twelve-tone equal temperament on every fifth ([[Cycles as Temperaments]]). Evenly spread sets are the ones on the site's skin.

**Tunings.** The site's three tunings are three ways to share out a comma. A Collatz cycle is a fourth kind, in which the notes themselves decide how much each fifth is tempered.

## What maps only loosely — Verified

**Seven notes out of twelve.** A dropping word with 7 odd steps has 12 steps, so it is literally a seven-note subset of twelve, a point on layer 7 of the site's ball. There are 66 seven-note set classes up to transposition. Exactly 30 of them have a rotation that is a dropping word.

- **The major scale is not one of them.** It sits on the skin, and it is too even: a dropping word must stay above its starting note until the last step, which needs the fifths bunched at the front.
- The 30 lie somewhat nearer the axis than the other 36: mean distance from the axis 0.38 against 0.47, where 1 is the skin.
- The word that shadows the −17 cycle, 1111 0 111 0000, sits at 0.40.

**Distance from the axis is not the right ruler.** Across the 2652 twelve-note temperaments it predicts how even the temperament is only weakly (r = −0.18). The word's discrepancy does it well (r = +0.92). Both measure evenness; the Fourier coefficient is the blunter of the two.

## What does not map — Dead end

- **Opposites.** On the ball a set and its complement are antipodes. The complement of a parity word swaps odd and even steps, which turns the cell (k, s) into (k, k − s). I found no Collatz meaning for it.
- **Thirds.** The site's just tuning uses the prime 5. Collatz does not hear it: stopping times of m and 5m are uncorrelated and never equal ([[The Consonance Profile]]). The map 5x+1 does, in its own comb.

## Baryon acoustic oscillations

The site has nothing about them; the resemblance is in the look of the rosette. The mathematical counterpart in Collatz is not in this picture but in the stopping times: a preferred separation and its overtones. See [[The Comma Comb]], section "The acoustic peaks".

## Sources

The site was read on 2026-12-05 from a rendered copy and its page source. Quotations are from the page. Fourier coefficients of pitch-class sets: Lewin (1959), Quinn (2006), Amiot, Yust. Maximally even sets: Clough and Douthett (1991). Well-formed scales: Carey and Clampitt (1989).

## Related

[[Orbits as Melodies, Classes as Scales]] · [[Cycles as Temperaments]] · [[The Comma Comb]] · [[00 Index]]
