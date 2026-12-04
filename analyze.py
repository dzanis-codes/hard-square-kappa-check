"""Check claims of 700954c7 from lambda_cw.json (rigorous rational brackets of lambda_m)."""
import json
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 80
KREF = mp.mpf("1.5030480824753322643220663294755536893857810")   # OEIS A085850 (Baxter 1999 lineage), 43 digits
KCLAIMED_PUB = mp.mpf("1.5030480824753322643220663329")             # value quoted as 'published' in the finding
KEST_CLAIMED = mp.mpf("1.503048082475332264322064263554")           # finding's Wynn estimate

L = json.load(open("lambda_cw.json"))
lo = {d["m"]: mp.mpf(Fraction(d["lo"]).numerator) / Fraction(d["lo"]).denominator for d in L}
hi = {d["m"]: mp.mpf(Fraction(d["hi"]).numerator) / Fraction(d["hi"]).denominator for d in L}
mid = {m: (lo[m] + hi[m]) / 2 for m in lo}
M = max(lo)


def wynn(seq):
    """Wynn epsilon table; returns the deepest even-column entry and the even columns' last entries."""
    e_prev = [mp.mpf(0)] * (len(seq) + 1)
    e_cur = list(seq)
    evens = [seq[-1]]
    k = 0
    while len(e_cur) > 1:
        e_next = [e_prev[i + 1] + 1 / (e_cur[i + 1] - e_cur[i]) for i in range(len(e_cur) - 1)]
        e_prev, e_cur = e_cur, e_next
        k += 1
        if k % 2 == 0:
            evens.append(e_cur[-1])
    return evens


def g(x, n=12):
    return mp.nstr(x, n)


print("published value quoted in the finding vs OEIS A085850: diff =", g(KCLAIMED_PUB - KREF, 3))
print("finding's estimate vs OEIS:", g(KEST_CLAIMED - KREF, 3), "  vs its own quoted value:", g(KEST_CLAIMED - KCLAIMED_PUB, 3))
print("\n m   root lam^(1/m)-k   ratio r_m-k        bracket lo=lam^(1/(m+1))   hi=lam^(1/m)   contains?")
for m in range(1, M + 1):
    r = mid[m + 1] / mid[m] - KREF if m < M else None
    blo = lo[m] ** (mp.mpf(1) / (m + 1)); bhi = hi[m] ** (mp.mpf(1) / m)
    print(f"{m:2d}  {g(mid[m]**(mp.mpf(1)/m)-KREF,3):>12s}  {g(r,3) if r is not None else '':>12s}   {g(blo,11)}  {g(bhi,11)}  {blo <= KREF <= bhi}")

for top in (20, M):
    r = [mid[m + 1] / mid[m] for m in range(1, top)]
    ev = wynn(r)
    print(f"\nWynn epsilon on r_1..r_{top-1} (lambda up to m={top}); deepest even column {2*(len(ev)-1)}:")
    for j, e in enumerate(ev[-4:]):
        print("   ", mp.nstr(e, 32), " diff vs OEIS", g(e - KREF, 3))
    if top == 20:
        print("   finding reported 1.503048082475332264322064263554; ours - theirs =", g(ev[-1] - KEST_CLAIMED, 3))

# rigorous widths
print("\nmax relative width of lambda brackets:", g(max((hi[m] - lo[m]) / lo[m] for m in lo), 3))
