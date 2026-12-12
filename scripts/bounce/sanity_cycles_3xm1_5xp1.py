"""
Sanity check used in the zeta/RH literature audit (2026-10-03).

Enumerates the small cycles of three maps that live on the same primes {2, 3} or {2, 5}
as the Collatz map, to make the point that "well-distributed primes" cannot be what
excludes loops: the prime distribution is identical for 3x+1, 3x-1 and 5x+1, yet only
3x+1 is conjectured to have a single cycle.

  T_{a,b}(n) = n/2 if n even, else a*n + b.

For each map we iterate every start 1 <= n <= LIMIT, cap at MAXSTEPS, and record the
distinct cycles reached (identified by their minimum element). Output: cycle minima and
lengths. Writes nothing but stdout.
"""
import sys

LIMIT = 10_000
MAXSTEPS = 10_000
CAP = 10**12  # treat as "escaped" (divergent or out of range)


def step(n, a, b):
    return n // 2 if n % 2 == 0 else a * n + b


def find_cycles(a, b):
    cycles = {}
    escaped = 0
    for n0 in range(1, LIMIT + 1):
        seen = {}
        n = n0
        for t in range(MAXSTEPS):
            if n in seen:
                # extract the cycle
                cyc = []
                m = n
                while True:
                    cyc.append(m)
                    m = step(m, a, b)
                    if m == n:
                        break
                key = min(cyc)
                cycles.setdefault(key, len(cyc))
                break
            if n > CAP:
                escaped += 1
                break
            seen[n] = t
            n = step(n, a, b)
        else:
            escaped += 1
    return cycles, escaped


def main():
    for (a, b, name) in [(3, 1, "3x+1"), (3, -1, "3x-1 (= 3x+1 on negatives)"), (5, 1, "5x+1")]:
        cycles, escaped = find_cycles(a, b)
        print(f"{name}: starts 1..{LIMIT}; distinct cycles = {len(cycles)}; "
              f"escaped/undecided = {escaped}")
        for key in sorted(cycles):
            print(f"   cycle min {key:>6}  length {cycles[key]}")


if __name__ == "__main__":
    main()
