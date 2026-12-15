# Crack 128 Big Numbers - make.fun entry
# Fastest exact prime factorisation for up to 128 integers below 2^62.
# Reads /input/<id>.in (the only file in /input) and writes the sorted
# prime factors of each number, one line per number, to
# /output/<id>.out. When /input holds no file it reads stdin and writes
# stdout instead, so the listing's public sample check passes either way.
#
# Design, cheapest test first:
#   1. One gcd against the primorial of the primes up to 100 strips every
#      small factor in a single C call; the extraction loop only runs
#      for numbers that actually have such a factor.
#   2. A perfect-square check with math.isqrt catches prime squares,
#      which Pollard rho would otherwise grind on like a hard semiprime.
#   3. Deterministic Miller-Rabin for 64-bit integers (the seven-base
#      set of Jim Sinclair) settles primes; pow() does the work in C.
#   4. Brent's variant of Pollard rho, with the gcd batched over blocks
#      of 64 steps, splits whatever composite remains. The polynomial
#      constant and start point are derived from n itself, so runs are
#      reproducible, and a failed cycle restarts with the next constant.
#      If Brent has run about 8000 steps without a factor, the smallest
#      factor is probably large, so one Pollard p-1 stage (bound 3000,
#      exponentiation in C via pow()) is tried mid-search: a factor p
#      whose p-1 is 3000-powersmooth falls out of a single gcd, and on
#      failure Brent resumes exactly where it left off. Extra powers of
#      the smallest primes are folded into the exponent, since p-1
#      often carries a large power of two. Running p-1 up front instead
#      measured slower: most composites have a factor Brent finds in
#      far fewer steps than the stage costs.
# Factors are collected in a list, sorted once at the end, and joined.

from math import gcd, isqrt, prod
from os import listdir, makedirs
from os.path import isdir, join

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97)
PRIMORIAL = prod(SMALL)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor <= 97).

    Small n needs fewer bases: (2, 3) below 1,373,653 and (2, 7, 61)
    below 4,759,123,141 are exact, which covers most split-off factors.
    """
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = BASES if n >= 4759123141 else (2, 7, 61) if n >= 1373653 else (2, 3)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


P1_EXPONENT = None


def p_minus_one(n):
    """Try one Pollard p-1 stage (bound 3000) on n; factor or None."""
    global P1_EXPONENT
    if P1_EXPONENT is None:
        limit = 3000
        sieve = bytearray(limit + 1)
        exponent = 2 ** 24 * 3 ** 12 * 5 ** 7 * 7 ** 5
        for p in range(2, limit + 1):
            if sieve[p]:
                continue
            if p * p <= limit:
                sieve[p * p::p] = b"\x01" * ((limit - p * p) // p + 1)
            q = p
            while q * p <= limit:
                q *= p
            exponent *= q
        P1_EXPONENT = exponent
    g = gcd(pow(2, P1_EXPONENT, n) - 1, n)
    return g if 1 < g < n else None


def brent(n, try_p1=True):
    """Return a nontrivial factor of composite n via Brent's rho.

    With try_p1, one Pollard p-1 stage is attempted once the search
    has run about 8000 steps (r reaching 4096) without success.
    Returns (factor, p1_ran) so callers know whether descendant
    factors can still benefit from a p-1 stage of their own.
    """
    c = 1
    p1_ran = False
    while True:
        y = (n % 1000003) + 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            if try_p1 and r >= 4096:
                try_p1 = False
                p1_ran = True
                d = p_minus_one(n)
                if d is not None:
                    return d, True
            x = y
            for _ in range(r >> 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 3):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                block = 64 if r - k > 64 else r - k
                for _ in range(block >> 2):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(block & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += block
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g, p1_ran
        c += 1


def factor_into(n, out):
    """Append the prime factors of n (unsorted) to out."""
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if p > g:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return
    # Each stack item carries whether a p-1 stage may still help it:
    # once the stage has run on an ancestor, no descendant factor can
    # satisfy it with the same base and exponent, so it is not retried.
    stack = [(n, True)]
    while stack:
        m, try_p1 = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append((root, try_p1))
            stack.append((root, try_p1))
            continue
        if is_prime(m):
            out.append(m)
            continue
        d, p1_ran = brent(m, try_p1)
        # Children keep their p-1 chance only if the stage never ran
        # on this ancestor; a run stage settles it for every
        # descendant factor, win or lose.
        keep = try_p1 and not p1_ran
        stack.append((d, keep))
        stack.append((m // d, keep))


def solve(data):
    nums = list(map(int, data.split()))
    lines = []
    for n in nums[1:1 + nums[0]]:
        out = []
        factor_into(n, out)
        out.sort()
        lines.append(" ".join(map(str, out)))
    return "\n".join(lines) + "\n"


def main():
    names = listdir("/input") if isdir("/input") else []
    names = [name for name in names if name.endswith(".in")]
    if names:
        name = names[0]
        with open(join("/input", name), "rb") as fh:
            data = fh.read()
        makedirs("/output", exist_ok=True)
        with open(join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(solve(data))
    else:
        import sys
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
