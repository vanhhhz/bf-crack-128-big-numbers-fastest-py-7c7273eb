import os
from math import gcd, isqrt


def solve():
    inp_dir = "/input"
    fname = os.listdir(inp_dir)[0]
    with open(f"{inp_dir}/{fname}", "rb") as f:
        data = f.read().split()

    n_count = int(data[0])
    nums = [int(data[i]) for i in range(1, n_count + 1)]

    # Odd primes up to 1009 (1009^2 = 1018081 > 10^6)
    small_primes = (
        3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
        71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
        149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
        227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293,
        307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383,
        389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
        467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569,
        571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647,
        653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
        751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839,
        853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941,
        947, 953, 967, 971, 977, 983, 991, 997, 1009,
    )
    p_prod = 1
    for p in small_primes:
        p_prod *= p

    bases_32 = (2, 7, 61)
    bases_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

    def is_prime(n):
        d = n - 1
        s = (d & -d).bit_length() - 1
        d >>= s
        bases = bases_32 if n < 4759123141 else bases_64
        for a in bases:
            a %= n
            if a == 0:
                continue
            x = pow(a, d, n)
            if x == 1 or x == n - 1:
                continue
            for _ in range(s - 1):
                x = (x * x) % n
                if x == n - 1:
                    break
            else:
                return False
        return True

    def pollard_brent(n):
        c = 1
        while True:
            y = 2
            r = 1
            q = 1
            g = 1
            while g == 1:
                x = y
                for _ in range(r):
                    y = (y * y + c) % n
                k = 0
                while k < r and g == 1:
                    ys = y
                    lim = 256 if r - k > 256 else r - k
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                    g = gcd(q, n)
                    k += lim
                r <<= 1
            if g == n:
                g = 1
                while g == 1:
                    ys = (ys * ys + c) % n
                    g = gcd(x - ys, n)
            if g != n:
                return g
            c += 1

    cache = {}
    out = []
    out_append = out.append

    for orig in nums:
        res = cache.get(orig)
        if res is not None:
            out_append(res)
            continue

        n = orig
        factors = []
        f_append = factors.append

        tz = (n & -n).bit_length() - 1
        if tz:
            factors.extend([2] * tz)
            n >>= tz

        if n > 1:
            g = gcd(n, p_prod)
            if g > 1:
                for p in small_primes:
                    if g % p == 0:
                        g //= p
                        n //= p
                        f_append(p)
                        while n % p == 0:
                            n //= p
                            f_append(p)
                        if g == 1:
                            break

        if n > 1:
            if n < 1018081 or is_prime(n):
                f_append(n)
            else:
                stack = [n]
                s_pop = stack.pop
                s_append = stack.append
                while stack:
                    m = s_pop()
                    if m < 1018081 or is_prime(m):
                        f_append(m)
                        continue
                    r = isqrt(m)
                    if r * r == m:
                        s_append(r)
                        s_append(r)
                        continue
                    d = pollard_brent(m)
                    s_append(d)
                    s_append(m // d)

        factors.sort()
        res = " ".join(map(str, factors))
        cache[orig] = res
        out_append(res)

    stem = fname[:-3] if fname.endswith(".in") else fname
    with open(f"/output/{stem}.out", "wb") as f:
        f.write(("\n".join(out) + "\n").encode("ascii"))


if __name__ == "__main__":
    solve()
