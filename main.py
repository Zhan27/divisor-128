"""Sigma(X) for up to 128 integers <= 2^62-1. Deterministic Miller-Rabin + Pollard-Brent."""
import os
from math import gcd
from random import Random

SMALL = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
# deterministic for < 3.3e24
BASES = [2,3,5,7,11,13,17,19,23,29,31,37]
rng = Random(1234567)

def is_prime(n):
    if n < 2: return False
    for p in SMALL:
        if n % p == 0: return n == p
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def pollard(n):
    if n % 2 == 0: return 2
    if n % 3 == 0: return 3
    while True:
        y = rng.randrange(1, n); c = rng.randrange(1, n); m = 128
        g = 1; r = 1; q = 1; ys = y; x = y
        while g == 1:
            x = y
            for _ in range(r): y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n); k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n: return g

def factor(n, out):
    if n == 1: return
    if is_prime(n): out.append(n); return
    d = pollard(n)
    factor(d, out); factor(n // d, out)

def sigma(n):
    fac = []
    factor(n, fac)
    fac.sort()
    result = 1; i = 0
    while i < len(fac):
        p = fac[i]; s = 1; pw = 1
        while i < len(fac) and fac[i] == p:
            pw *= p; s += pw; i += 1
        result *= s
    return result

def main():
    names = os.listdir("/input")
    with open(os.path.join("/input", names[0]), "rb") as f:
        data = f.read().split()
    nums = list(map(int, data[1:]))
    cache = {}
    out = []
    for x in nums:
        v = cache.get(x)
        if v is None:
            v = sigma(x); cache[x] = v
        out.append(str(v))
    os.makedirs("/output", exist_ok=True)
    with open(os.path.join("/output", names[0].rsplit(".",1)[0] + ".out"), "w") as f:
        f.write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
