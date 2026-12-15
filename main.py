"""Sum of all positive divisors for up to 128 integers below 2^62.

Reads /input/<id>.in and writes /output/<id>.out (stdin/stdout locally).
Factorisation: trial division by small primes, deterministic Miller-Rabin
for 64-bit integers, then Pollard-Brent rho for the hard remainder.
"""

import glob
import os
import sys
from collections import Counter
from math import gcd

# Deterministic Miller-Rabin bases for every integer below 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, ok in enumerate(sieve) if ok]


SMALL = small_primes()


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    """One nontrivial factor of composite n, Pollard-Brent style."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                # Batch 64 steps per gcd; ys stays at the last safe state
                # so the single-step backtrack below can isolate a factor.
                for _ in range(min(64, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1  # this constant failed on n; try the next one


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    factors = []
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
        if n == 1:
            break
    if n > 1:
        factor(n, factors)
    total = 1
    for p, e in Counter(factors).items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    inputs = sorted(glob.glob("/input/*.in"))
    if inputs:
        with open(inputs[0], encoding="utf-8") as f:
            data = f.read().split()
    else:
        data = sys.stdin.read().split()
    numbers = [int(x) for x in data[1:1 + int(data[0])]] if data else []
    cache = {}
    lines = []
    for x in numbers:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    text = "\n".join(lines) + ("\n" if lines else "")
    if inputs:
        os.makedirs("/output", exist_ok=True)
        name = os.path.basename(inputs[0])[:-3] + ".out"
        with open(os.path.join("/output", name), "w", encoding="utf-8") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
