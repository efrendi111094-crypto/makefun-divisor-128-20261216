"""sigma(X), sum of all positive divisors, for up to 128 X below 2^62.

Small factors are stripped by trial division, squares caught exactly
with isqrt, primality decided by the Miller-Rabin bases proven below
2^64, and the rest split by Pollard-Brent rho with batched gcds.
"""

import os
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def prime(n):
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        a %= n
        if not a:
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
    c = 1
    while True:
        y, r, q, g = c + 1, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(64, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g, k = gcd(q, n), k + 64
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def collect(n, counts):
    if n == 1:
        return
    root = isqrt(n)
    if root * root == n:
        collect(root, counts)
        collect(root, counts)
    elif prime(n):
        counts[n] = counts.get(n, 0) + 1
    else:
        d = rho(n)
        collect(d, counts)
        collect(n // d, counts)


def sigma(x):
    counts = {}
    for p in SMALL:
        if p * p > x:
            break
        while x % p == 0:
            x //= p
            counts[p] = counts.get(p, 0) + 1
    collect(x, counts)
    total = 1
    for p, e in counts.items():
        total *= p + 1 if e == 1 else (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        src = open("/input/" + names[0], "rb")
        data = src.read()
        src.close()
    else:
        import sys
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    out = ("\n".join(lines) + "\n").encode()
    if names:
        os.makedirs("/output", exist_ok=True)
        dst = open("/output/" + names[0][:-3] + ".out", "wb")
        dst.write(out)
        dst.close()
    else:
        import sys
        sys.stdout.buffer.write(out)


if __name__ == "__main__":
    main()
