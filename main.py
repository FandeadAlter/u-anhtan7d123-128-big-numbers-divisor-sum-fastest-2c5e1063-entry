import os
from math import gcd, isqrt
from random import Random

_s = bytearray(b"\x01") * 251
for _i in range(2, 16):
    if _s[_i]:
        _s[_i * _i :: _i] = b"\x00" * len(_s[_i * _i :: _i])
SMALL = [i for i in range(2, 251) if _s[i]]
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
rng = Random(20261216)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:  # deterministic for n < 2**64
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    """One proper factor of composite n, Brent's rho with batched gcd."""
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        g, r, q = 1, 1, 1
        x = ys = 0
        while g == 1 and r <= 1 << 20:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(64, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:  # replay the last batch one step at a time
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        # unlucky walk: restart with fresh y and c


def factor(n, out):
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out[m] = out.get(m, 0) + 1
            continue
        root = isqrt(m)
        if root * root == m:  # p**2 near 2**31 would be rho's worst case
            sub = {}
            factor(root, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 2 * e
            continue
        if gcd(m, PRIMORIAL) > 1:
            for p in SMALL:
                if p * p > m:
                    break
                while m % p == 0:
                    out[p] = out.get(p, 0) + 1
                    m //= p
                if m == 1:
                    break
            if m == 1:
                continue
            if is_prime(m):
                out[m] = out.get(m, 0) + 1
                continue
        d = pollard(m)
        stack.append(d)
        stack.append(m // d)


def sigma(n):
    fac = {}
    factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    names = os.listdir("/input") if os.path.isdir("/input") else []
    if names:
        with open("/input/" + names[0], "rb") as f:
            data = f.read()
    else:
        import sys

        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]] if nums else []:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    text = "\n".join(lines) + ("\n" if lines else "")
    if names:
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + names[0][:-3] + ".out", "w") as f:
            f.write(text)
    else:
        print(text, end="")


main()
