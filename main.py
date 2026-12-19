#!/usr/bin/env python3
"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Pipeline per number, cheapest test first:
  1. one gcd against the primorial of the primes below 1000 strips every
     small factor at once (smooth numbers finish here);
  2. exact square / cube roots collapse prime powers instantly;
  3. primality is decided exactly: Miller-Rabin bases 2, 7, 61 below
     2^32, Baillie-PSW (base-2 Miller-Rabin + strong Lucas) above it,
     which is proven correct for every integer below 2^64;
  4. Pollard's rho with Brent's cycle search and a gcd every 128 steps
     splits what is left, retrying with the next polynomial constant
     whenever a cycle closes without exposing a factor.
Sigma is then the product of (p^(e+1) - 1) / (p - 1) over the factors.
"""

import os
from math import cbrt, gcd, isqrt

# Sieve the primes below 1000 and their product (the primorial).
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\0\0"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\0" * len(_sieve[_i * _i :: _i])
SMALL_PRIMES = [i for i in range(1000) if _sieve[i]]
PRIMORIAL = 1
for _p in SMALL_PRIMES:
    PRIMORIAL *= _p
del _sieve, _i, _p


def _jacobi(a, n):
    """Jacobi symbol (a / n) for odd positive n."""
    a %= n
    result = 1
    while a:
        while not a & 1:
            a >>= 1
            if n & 7 in (3, 5):
                result = -result
        a, n = n, a
        if a & 3 == 3 and n & 3 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _is_prime(n):
    """Exact primality for n < 2^64 (caller removed factors < 1000)."""
    if n < 4294967296:  # bases 2, 7, 61 decide every n below 2^32
        d = n - 1
        s = (d & -d).bit_length() - 1
        d >>= s
        for a in (2, 7, 61):
            if a % n == 0:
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
    # Baillie-PSW: strong Miller-Rabin base 2, then a strong Lucas test.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    # First D in 5, -7, 9, -11, ... with Jacobi(D, n) = -1.
    big_d = 5
    while True:
        j = _jacobi(big_d, n)
        if j == -1:
            break
        if j == 0:
            return False
        big_d = -(big_d + 2) if big_d > 0 else -(big_d - 2)
    q = (1 - big_d) // 4
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Lucas sequences U_d, V_d for P = 1, tracking Q^d alongside.
    u, v, qk = 1, 1, q
    for bit in bin(d)[3:]:
        u = u * v % n
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if bit == "1":
            u, v = u + v, big_d * u + v
            u = (u // 2 if not u & 1 else (u + n) // 2) % n
            v = (v // 2 if not v & 1 else (v + n) // 2) % n
            qk = qk * q % n
    if u == 0 or v == 0:
        return True
    for _ in range(s - 1):
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if v == 0:
            return True
    return False


def _pollard_brent(n):
    """A nontrivial factor of composite n (no factor below 1000)."""
    c = 1
    while True:
        y, r, g, x, ys = 2, 1, 1, 0, 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                for _ in range(128 if 128 < r - k else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:  # batch overshot: replay it one step at a time
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this polynomial cycled dry; try the next constant


def sigma(n0):
    """Sum of all positive divisors of n0."""
    factors = {}
    stack = [n0]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        # Strip every prime factor below 1000 with a single gcd.
        g = gcd(n, PRIMORIAL)
        if g > 1:
            rest = g
            for p in SMALL_PRIMES:
                if p * p > rest:
                    p = rest  # what is left of g is itself prime
                if rest % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    factors[p] = factors.get(p, 0) + e
                    while rest % p == 0:
                        rest //= p
                    if rest == 1:
                        break
            if n == 1:
                continue
        root = isqrt(n)
        if root * root == n:
            stack.append(root)
            stack.append(root)
            continue
        if n > 1000000000:
            cube_root = round(cbrt(n))
            if cube_root * cube_root * cube_root == n:
                stack.extend((cube_root, cube_root, cube_root))
                continue
        if _is_prime(n):
            factors[n] = factors.get(n, 0) + 1
            continue
        # A few Fermat steps split products of two close primes, which
        # are rho's slowest case, for the price of a few square roots.
        a = root + 1
        for _ in range(16):
            b2 = a * a - n
            b = isqrt(b2)
            if b * b == b2:
                stack.append(a - b)
                stack.append(a + b)
                break
            a += 1
        else:
            d = _pollard_brent(n)
            stack.append(d)
            stack.append(n // d)
    total = 1
    for p, e in factors.items():
        if e == 1:
            total *= p + 1
        elif e == 2:
            total *= p * p + p + 1
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as handle:
        data = handle.read().split()
    numbers = list(map(int, data[1 : 1 + int(data[0])]))
    cache = {}
    answers = []
    for n in numbers:
        answer = cache.get(n)
        if answer is None:
            answer = cache[n] = sigma(n)
        answers.append(str(answer))
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open("/output/" + out_name, "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
