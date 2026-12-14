# For every toy level e and every listed q with 2^e - q good: the pair (a1, a2),
# every k < e and every (c1, c2) with c1^2 + c2^2 = 2^k - q, and the low bits
# on which (a1, a2) agrees with (c1, c2) up to signs and order.
import math, sys
QS = [3, 23, 47, 59, 83, 239]
def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def reps(n):
    out = []
    c1 = 0
    while 2*c1*c1 <= n:
        r = n - c1*c1
        c2 = math.isqrt(r)
        if c2*c2 == r: out.append((c1, c2))
        c1 += 1
    return out
def v2(x, cap):
    if x == 0: return cap
    return min(cap, (x & -x).bit_length() - 1)
def agree(a, c, cap):
    # bits on which a = +-c
    return max(v2(a - c, cap), v2(a + c, cap))
def closings(e, q, a1, a2, kmax=None):
    rows = []
    for k in range(1, (kmax or e - 1) + 1):
        n = (1 << k) - q
        if n <= 0: continue
        for (x, y) in reps(n):
            best = None
            for (c1, c2) in {(x, y), (y, x)}:
                t1, t2 = agree(a1, c1, k), agree(a2, c2, k)
                if best is None or min(t1, t2) > min(best[2], best[3]) or (min(t1,t2) == min(best[2],best[3]) and t1+t2 > best[2]+best[3]):
                    best = (c1, c2, t1, t2)
            rows.append((k,) + best)
    return rows
if __name__ == "__main__":
    for e in range(6, 28, 2):
        for q in QS:
            n = (1 << e) - q
            if q >= (1 << e) or not is_prime(n) or n % 4 != 1: continue
            (x, y) = reps(n)[0]
            a1, a2 = (x, y) if x % 2 else (y, x)
            m = v2(a2, 99)
            print(f"e={e} q={q} a1={a1} a2={a2} m={m} half={e//2}")
            for (k, c1, c2, t1, t2) in closings(e, q, a1, a2):
                print(f"   k={k} 2^k-q={(1<<k)-q} c=({c1},{c2}) agree bits a1:{t1} a2:{t2}")
