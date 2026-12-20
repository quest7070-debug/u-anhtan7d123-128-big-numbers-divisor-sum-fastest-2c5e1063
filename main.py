# Sigma sieve: strip small primes, prove the rest with the seven-base
# Miller-Rabin set deciding every integer below 2^64, split composites
# with Brent's Pollard rho (batched gcd, deterministic constants).
from math import gcd
from os import environ, listdir, makedirs, path

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97]
BASES = [2, 325, 9375, 28178, 450775, 9780504, 1795265022]


def is_prime(n):
    for p in SMALL:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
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


def rho(n):
    if n % 2 == 0:
        return 2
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
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g, k = gcd(q, n), k + 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac, n = [], x
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            fac.append(p)
            n //= p
    factor(n, fac)
    total = 1
    for p in set(fac):
        total *= (p ** (fac.count(p) + 1) - 1) // (p - 1)
    return total


in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
name = [f for f in listdir(in_dir) if f.endswith(".in")][0]
with open(path.join(in_dir, name), "rb") as fh:
    nums = list(map(int, fh.read().split()))
cache = {}
lines = []
for x in nums[1:1 + nums[0]]:
    if x not in cache:
        cache[x] = sigma(x)
    lines.append(str(cache[x]))
makedirs(out_dir, exist_ok=True)
with open(path.join(out_dir, name[:-3] + ".out"), "w") as fh:
    fh.write("\n".join(lines) + "\n")
