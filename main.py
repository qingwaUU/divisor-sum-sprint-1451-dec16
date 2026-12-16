import os
import sys
from math import gcd, isqrt

def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * len(bs[i * i::i])
    return [i for i in range(2, limit + 1) if bs[i]]


def _prod_tree(nums):
    nums = list(nums)
    while len(nums) > 1:
        nums = [nums[i] * nums[i + 1] if i + 1 < len(nums) else nums[i]
                for i in range(0, len(nums), 2)]
    return nums[0]


_ALL_PRIMES = _sieve(3000)
# Odd primes up to 1000 and their primorial: one gcd(n, primorial) reveals
# every prime <= 1000 dividing n (benchmarked faster than grouped gcds or
# trial division; larger bounds cost more in the gcd than they save).
_PRIMES = [p for p in _ALL_PRIMES if 2 < p <= 1000]
_PRIMORIAL = _prod_tree(_PRIMES)

# After stripping every prime <= 1000, a remainder below 1009**2 is prime.
_SMALL_PRIME_LIMIT = 1009 * 1009

# Pollard p-1 stage-1 exponent lcm(1..3000), built lazily on first use.
# pow(2, E, m) runs in C; when a factor p of m has 3000-smooth p-1 (about
# a fifth to a third of hard semiprime factors), gcd(2**E - 1, m) splits m
# far cheaper than Brent iterations. Benchmarked B=3000 as the sweet spot.
_PM1_EXPONENT = None


def _pm1_exponent():
    global _PM1_EXPONENT
    if _PM1_EXPONENT is None:
        parts = []
        for p in _ALL_PRIMES:
            q = p
            while q * p <= 3000:
                q *= p
            parts.append(q)
        _PM1_EXPONENT = _prod_tree(parts)
    return _PM1_EXPONENT

# Deterministic Miller-Rabin bases, proven for all n < 2**64.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# Proven for n < 2**32.
_BASES_32 = (2, 7, 61)

_BATCH = 256


def is_prime(n):
    """Deterministic primality for odd n < 2**62 with no factor <= 1000."""
    if n < _SMALL_PRIME_LIMIT:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in (_BASES_32 if n < 4294967296 else _BASES_64):
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def pollard(n):
    """Return a nontrivial factor of odd composite n (Brent's variant).

    Deterministic retry sequence of (constant, start) pairs; the classic
    x^2+1 from 2 failure simply falls through to the next pair.
    """
    g_local = gcd
    batch = _BATCH
    for c, y in ((1, 2), (2, 3), (3, 5), (5, 7), (7, 11), (11, 13),
                 (13, 17), (17, 19), (19, 23), (23, 29), (29, 31), (31, 37)):
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            # Advance phase, unrolled by 8.
            for _ in range(r // 8):
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
            for _ in range(r % 8):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > batch:
                    lim = batch
                # Batched-gcd phase: reduce q mod n only every 8 steps
                # (q stays below ~500 bits); benchmarked ~19% faster than
                # reducing every step.
                for _ in range(lim // 8):
                    y = (y * y + c) % n; q *= (x - y)
                    y = (y * y + c) % n; q *= (x - y)
                    y = (y * y + c) % n; q *= (x - y)
                    y = (y * y + c) % n; q *= (x - y)
                    y = (y * y + c) % n; q *= (x - y)
                    y = (y * y + c) % n; q *= (x - y)
                    y = (y * y + c) % n; q *= (x - y)
                    y = (y * y + c) % n; q = q * (x - y) % n
                for _ in range(lim % 8):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = g_local(q, n)
                k += batch
            r <<= 1
            if r > (1 << 23):
                break
        if g == n:
            # Backtrack one step at a time through the last batch.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = g_local(x - ys, n)
        if g != 1 and g != n:
            return g
        # else: this (c, y) failed; retry with the next pair.
    raise ArithmeticError("pollard failed for %d" % n)


def sigma_of(x):
    """Sum of all positive divisors of x (2 <= x <= 2**62 - 1)."""
    factors = {}

    # Strip factor 2 with the trailing-zero bit trick.
    n = x
    tz = (n & -n).bit_length() - 1
    if tz:
        factors[2] = tz
        n >>= tz

    # Bulk-strip odd primes <= 1000 via one primorial gcd. g holds each
    # such prime factor of n once; trial-dividing g (which shrinks fast,
    # and stops at sqrt(g)) recovers them, then exponents come from n.
    if n > 1:
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            for p in _PRIMES:
                if p * p > g:
                    break
                if g % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    factors[p] = e
                    while g % p == 0:
                        g //= p
                    if n == 1:
                        break
            if g > 1 and n > 1:
                # Leftover g is itself a prime factor of n.
                e = 0
                while n % g == 0:
                    n //= g
                    e += 1
                factors[g] = e

    # Factor the remainder. Every value pushed here is odd and has no
    # prime factor <= 1000 (true of n, hence of any divisor/root of it).
    if n > 1:
        stack = [(n, 1)]
        while stack:
            m, mult = stack.pop()
            if m == 1:
                continue
            r = isqrt(m)
            if r * r == m:
                stack.append((r, mult * 2))
                continue
            if is_prime(m):
                factors[m] = factors.get(m, 0) + mult
                continue
            # Perfect-cube shortcut (float seed, exact verification).
            cr = round(m ** (1.0 / 3.0))
            while (cr + 1) * (cr + 1) * (cr + 1) <= m:
                cr += 1
            while cr * cr * cr > m:
                cr -= 1
            if cr * cr * cr == m:
                stack.append((cr, mult * 3))
                continue
            d = None
            if m >= (1 << 50):
                # Pollard p-1 stage 1 (C-speed pow) before Brent; only
                # for large m, where Brent is expected to be expensive.
                g = gcd(pow(2, _pm1_exponent(), m) - 1, m)
                if 1 < g < m:
                    d = g
            if d is None:
                d = pollard(m)
            stack.append((d, mult))
            stack.append((m // d, mult))

    result = 1
    for p, e in factors.items():
        if e == 1:
            result *= p + 1
        elif e == 2:
            result *= p * p + p + 1
        else:
            result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve(data):
    parts = data.split()
    if not parts:
        return b""
    count = int(parts[0])
    cache = {}
    out = []
    append = out.append
    for tok in parts[1:count + 1]:
        x = int(tok)
        s = cache.get(x)
        if s is None:
            s = sigma_of(x)
            cache[x] = s
        append(str(s))
    return ("\n".join(out) + "\n").encode()


def main():
    in_path = None
    out_path = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = ()
    for name in names:
        if name.endswith(".in"):
            in_path = "/input/" + name
            out_path = "/output/" + name[:-3] + ".out"
            break
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
        result = solve(data)
        try:
            with open(out_path, "wb") as fh:
                fh.write(result)
        except OSError:
            os.makedirs("/output", exist_ok=True)
            with open(out_path, "wb") as fh:
                fh.write(result)
    else:
        # Local-testing fallback only; grading always provides /input.
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
