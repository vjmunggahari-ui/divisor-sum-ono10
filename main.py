"""Exact divisor sums for up to 128 integers below 2^62.

Trial division strips small factors, deterministic Miller-Rabin
(7 bases, valid below 2^64) tests primality, and Brent's Pollard
rho splits the remaining composites.
"""
from math import gcd, isqrt
from os import environ, listdir, makedirs, path

SMALL = []  # primes below 1000
for _i in range(2, 1000):
    if all(_i % _p for _p in SMALL if _p * _p <= _i):
        SMALL.append(_i)


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if not a:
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


def rho(n):
    """A nontrivial factor of composite n; restarts with x^2+c, c=1,2,..."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1 and r <= 1 << 20:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(256, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


def sigma(n):
    fac = {}
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            fac[p] = fac.get(p, 0) + 1
            n //= p
    stack = [(n, 1)] if n > 1 else []
    while stack:
        m, mult = stack.pop()
        r = isqrt(m)
        if r * r == m:
            stack.append((r, 2 * mult))
        elif is_prime(m):
            fac[m] = fac.get(m, 0) + mult
        else:
            d = rho(m)
            stack.append((d, mult))
            stack.append((m // d, mult))
    total = 1
    for p, e in fac.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in listdir(in_dir) if f.endswith(".in")][0]
    with open(path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    cache, out = {}, []
    for token in data[1:1 + int(data[0])]:
        x = int(token)
        if x not in cache:
            cache[x] = sigma(x)
        out.append(str(cache[x]))
    makedirs(out_dir, exist_ok=True)
    with open(path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
