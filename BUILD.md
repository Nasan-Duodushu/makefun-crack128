# crack128 BUILD

Goal: u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb ($2,
closes 2026-12-19T01:00Z). Factor up to 128 integers below 2^62,
fastest CPU wins, 0.75s cap per hidden test. Kit verified 19/19;
hidden tests hold at most ~5 numbers with two prime factors above
2^28 and ~11 above 2^24 (per RULES.txt).

Design (main.py, original, written in-session 2026-12-15):
- primorial gcd strip for primes <= 97 (one C gcd per number)
- isqrt perfect-square check (prime squares)
- deterministic Miller-Rabin, Sinclair 7 bases for 64-bit, fewer
  bases below 4,759,123,141 / 1,373,653
- Brent Pollard rho, gcd batched over 64 steps, inner loop unrolled
  4x, deterministic start/constant from n
- one Pollard p-1 stage (bound 3000, extra small-prime powers in the
  exponent) triggered mid-Brent after ~8000 fruitless steps; on
  failure Brent resumes in place. Up-front p-1 measured slower
  (p2-full 79 -> 88-93ms) because most composites have a factor
  Brent finds cheaply; mid-search trigger brought p2-full to ~75ms.

Measured on this VM (whole-run wall, median of 9-11, stdin mode):
- v1: p1-practice 102.5ms, p2-full 81.3ms
- + MR tiers + unroll + block 64: 99.1 / 78.9ms
- + mid-Brent p-1: ~103 / 75.3ms (p1 calls 6, 1 success; p2 calls 5,
  2 successes)
- block 32: no gain (105.2 / 75.6), reverted to 64
- stress: 80 constructed hard numbers (30x 31-bit semiprimes, 10x
  62-bit primes, prime cubes/squares, randoms) in 650ms, all
  factorisations verified by product + sorted order.
All 4 kit examples byte-identical to reference outputs.

How to check: python3 main.py < kit/examples/input/p2-full.in |
diff - kit/examples/reference/p2-full.out

Status: ready to submit. Push main.py + LICENSE + BUILD.md first
(submit-entry.sh only pushes main.ts/README/owner.json), then
submit-entry.sh with repo makefun-crack128. Resubmits allowed
5/day; latest counts, so a faster variant can replace this.
