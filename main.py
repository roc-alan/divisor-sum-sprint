"""Divisor Sum Sprint solver.

Reads N then N integers X (2 <= X < 2^62) and prints, one per line,
the sum of all positive divisors of X.

If the input directory (MAKEFUN_INPUT_DIR, default /input) holds .in
files, each is solved into the matching .out file in the output
directory (MAKEFUN_OUTPUT_DIR, default /output). Otherwise the input
is read from stdin and written to stdout.

Method: sigma is multiplicative, so each X is factored. Small primes
are trial-divided out first; what remains is tested with the
deterministic Miller-Rabin base set for 64-bit integers and split
with Brent's variant of Pollard's rho (batched gcd) until every
factor is prime. Results are cached across the batch.
"""

import sys
from math import gcd, isqrt
from os import environ, listdir, makedirs
from random import randrange


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


_SMALL = _small_primes()

# Deterministic Miller-Rabin bases for integers below 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def _rho(n):
    """One nontrivial factor of composite n (Brent's rho)."""
    if n % 2 == 0:
        return 2
    while True:
        y = randrange(1, n)
        c = randrange(1, n)
        m = 128
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                # Accumulate the difference product, reducing mod n
                # only every eighth factor: fewer big-int mods.
                for i in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q *= x - y
                    if i & 7 == 7:
                        q %= n
                q %= n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Degenerate polynomial for this n; retry with fresh constants.


def _factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        _factor(root, out)
        _factor(root, out)
        return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)


_CACHE = {}


def sigma(x):
    cached = _CACHE.get(x)
    if cached is not None:
        return cached
    n = x
    result = 1
    for p in _SMALL:
        if p * p > n:
            break
        if n % p == 0:
            term = 1
            power = 1
            while n % p == 0:
                n //= p
                power *= p
                term += power
            result *= term
            if n == 1:
                break
    if n > 1:
        factors = []
        _factor(n, factors)
        factors.sort()
        i = 0
        while i < len(factors):
            p = factors[i]
            term = 1
            power = 1
            while i < len(factors) and factors[i] == p:
                i += 1
                power *= p
                term += power
            result *= term
    _CACHE[x] = result
    return result


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    return "\n".join(str(sigma(x)) for x in nums[1:1 + nums[0]]) + "\n"


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [name for name in listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        makedirs(out_dir, exist_ok=True)
        for name in sorted(names):
            with open(in_dir + "/" + name, "rb") as f:
                data = f.read()
            with open(out_dir + "/" + name[:-3] + ".out", "w") as f:
                f.write(solve_batch(data))
    else:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
