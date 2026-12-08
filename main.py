"""0/1 Knapsack Blitz v3 -- exact solver, optimised for CPU time.

Reads one batch from /input/<id>.in, writes one answer per case to
/output/<id>.out. Pure Python 3.13 standard library.

Per case (n = usable items, W = capacity):
  * nothing usable -> 0; every usable item fits -> sum of values.
  * else the cheaper of two SWAR-packed dynamic programs: capacity DP
    (one Python int holds dp[c] for every capacity in fixed-width
    fields; each item is a shift + add + per-field max, all big-int
    ops in C) or value DP (dp[v] = min weight). Field width for the
    capacity DP comes from a fractional-knapsack upper bound, so it
    is as small as the answer allows.
  * n <= 30 with both packed DPs astronomically large -> branch and
    bound (density order + fractional bound, node cap 2000) when the
    densities spread enough for the bound to prune; meet in the
    middle when the densities are near-equal (there the bound is
    useless and the tree explodes) or the node cap is hit. The
    near-equal meet in the middle scans the left half straight
    from its sorted subset codes, since its Pareto frontier would
    be nearly every subset anyway.
Exact pruning before the DP: per weight keep the top floor(W/w)
values; drop an item dominated by a strictly lighter item of at
least its value that cannot coexist with it (weights sum > W).
"""

import os
import sys
from bisect import bisect_right

_cache = {}
_highmask_cache = {}


def _consts(nf, b):
    c = _cache.get((nf, b))
    if c is None:
        f = b + 1
        ones = ((1 << (nf * f)) - 1) // ((1 << f) - 1)
        c = (f, ones << b, (1 << f) - 1, ones, (1 << b) - 1,
             (1 << (nf * f)) - 1)
        _cache[(nf, b)] = c
    return c


def _frac_bits(items, W):
    """Bit length of a safe upper bound on the optimum (fractional
    knapsack value + max single value, covering float/order slop)."""
    srt = sorted(items, key=lambda t: t[1] / t[0], reverse=True)
    cap = W
    ub = 0.0
    mx = 0
    for w, v in items:
        if v > mx:
            mx = v
    for w, v in srt:
        if w <= cap:
            ub += v
            cap -= w
        else:
            ub += v * cap / w
            break
    return (int(ub) + mx + 2).bit_length()


def _cap(items, W, b):
    """Max value, SWAR-packed capacity DP with field width b.

    cand = ((P + v*ONES) << s) & FULL: adding v to every field
    before the shift puts P[c-w]+v in field c and 0 below w. It
    cannot overflow a field: any such sum is a feasible value, so
    it is below 2**b, and no carry crosses a field boundary.
    """
    if b == 0:
        return 0
    nf = W + 1
    f, G, _, ONES, MASKB, FULL = _consts(nf, b)
    P = 0
    for w, v in items:
        s = w * f
        cand = ((P + v * ONES) << s) & FULL
        d = (cand | G) - P
        m = ((d & G) >> b) * MASKB
        P = P + (d & m)
    return (P >> (W * f)) & MASKB


def _highmask(nf, b, k):
    h = _highmask_cache.get((nf, b, k))
    if h is None:
        _, _, _, _, _, FULL = _consts(nf, b)
        h = FULL - ((1 << (k * (b + 1))) - 1) if k else FULL
        _highmask_cache[(nf, b, k)] = h
    return h


def _val(items, W, tw, vsum):
    """Max value, SWAR-packed value DP (dp[v] = min weight)."""
    mx = 0
    for w, _ in items:
        if w > mx:
            mx = w
    b = (tw + 2 * mx + 1).bit_length()
    S = (1 << b) - 1 - mx
    nf = vsum + 1
    f, G, _, ONES, MASKB, FULL = _consts(nf, b)
    P = S * ONES
    P &= ~MASKB
    for w, v in items:
        s = v * f
        cand = ((P + w * ONES) << s) & FULL
        t = (P | G) - cand
        m = ((t & G) >> b) * MASKB
        P = P - ((t & m) & _highmask(nf, b, v))
    u = ((W * ONES) | G) - P
    m = (u & G) >> b
    return (m.bit_length() - 1) // f if m else 0


def _bab(items, W, node_cap=2000):
    """Exact branch and bound, density order + fractional bound.

    Returns the optimum, or None when the node cap is hit (the
    caller then falls back to meet-in-the-middle). The fractional
    bound is computed inline per node from prefix sums + bisect.
    """
    items = sorted(items, key=lambda t: t[1] / t[0], reverse=True)
    n = len(items)
    pw = [0]
    pv = [0]
    for w, v in items:
        pw.append(pw[-1] + w)
        pv.append(pv[-1] + v)
    dens = [v / w for w, v in items]
    best = 0
    cap = W
    for w, v in items:
        if w <= cap:
            best += v
            cap -= w
    br = bisect_right
    nodes = 0
    stack = [(0, W, 0)]
    while stack:
        i, cap, val = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None
        if cap > 0 and i < n:
            j = br(pw, pw[i] + cap, i + 1, n + 1) - 1
            bnd = val + pv[j] - pv[i]
            if j < n:
                bnd += (cap - pw[j] + pw[i]) * dens[j]
            if bnd <= best:
                continue
        elif val <= best:
            continue
        if i >= n:
            if val > best:
                best = val
            continue
        w, v = items[i]
        if w <= cap:
            stack.append((i + 1, cap - w, val + v))
        stack.append((i + 1, cap, val))
    return best


def _mitm(items, W, raw_a=False):
    """Meet in the middle over Pareto frontiers only: a subset is
    kept when its value beats every lighter subset's, so each
    frontier is tiny (tens of entries, not 2**(n/2)) -- except when
    the values track the weights, where every subset is
    Pareto-optimal and the frontiers stay full size. The combine
    then walks the two frontiers with a single pointer instead of
    a binary search per entry: as the left weight grows, the room
    left for the right half only shrinks, so the pointer only
    moves down. With raw_a the left side is scanned straight from
    its sorted subset codes (the frontier would be nearly every
    subset anyway), unpacking each code on the fly."""
    h = len(items) // 2

    def gen(half):
        cs = [0]
        for w, v in half:
            s = (w << 40) | v
            cs += [c + s for c in cs]
        return sorted(cs)

    def frontier(codes):
        out = []
        best = -1
        for c in codes:
            v = c & 0xFFFFFFFFFF
            if v > best:
                best = v
                out.append((c >> 40, v))
        return out

    fb = frontier(gen(items[h:]))
    fw = [w for w, _ in fb]
    fv = [v for _, v in fb]
    ans = 0
    j = len(fw) - 1
    if raw_a:
        for c in gen(items[:h]):
            a = c >> 40
            lim = W - a
            if lim < 0:
                break
            while j >= 0 and fw[j] > lim:
                j -= 1
            if j >= 0:
                tot = (c & 0xFFFFFFFFFF) + fv[j]
                if tot > ans:
                    ans = tot
        return ans
    for a, va in frontier(gen(items[:h])):
        lim = W - a
        if lim < 0:
            break
        while j >= 0 and fw[j] > lim:
            j -= 1
        if j >= 0:
            tot = va + fv[j]
            if tot > ans:
                ans = tot
    return ans


def _exact30(items, W):
    """Exact solver for n <= 30 when both packed DPs are huge:
    branch and bound when the value densities spread enough for
    its fractional bound to prune, else meet in the middle (with
    the raw left-half scan: near-equal densities make the left
    frontier nearly every subset anyway)."""
    dens = [v / w for w, v in items]
    if min(dens) * 1.02 < max(dens):
        ans = _bab(items, W)
        if ans is not None:
            return ans
        return _mitm(items, W)
    return _mitm(items, W, raw_a=True)


def _prune(items, W):
    """Exact item pruning. Per weight keep the top floor(W/w)
    values (only when duplicates are common). Drop an item
    dominated by a strictly lighter item of at least its value
    that cannot coexist with it (weights sum > W); only items
    heavier than W/2 can be dominated at all, so only those are
    checked, against the best value among lighter items heavy
    enough to be incompatible."""
    byw = {}
    for w, v in items:
        l = byw.get(w)
        if l is None:
            byw[w] = [v]
        else:
            l.append(v)
    dup = len(items) - len(byw)
    if dup < len(items) // 10 and not any(w > W - w for w in byw):
        return items
    ws = sorted(byw)
    gw = []
    gv = []
    out = []
    for w in ws:
        vs = byw[w]
        if w > W - w:
            lo = W - w
            el = bisect_right(gw, lo)
            dom = max(gv[el:]) if el < len(gv) else -1
            vs.sort(reverse=True)
            k = W // w
            cnt = 0
            for v in vs:
                if v <= dom:
                    break
                out.append((w, v))
                cnt += 1
                if cnt >= k:
                    break
        elif dup >= len(items) // 10:
            vs.sort(reverse=True)
            out.extend((w, v) for v in vs[:W // w])
        else:
            out.extend((w, v) for v in vs)
        gw.append(w)
        gv.append(max(vs))
    return out if len(out) < len(items) else items


def _solve(items, W):
    n = len(items)
    if n == 0:
        return 0
    tw = 0
    vsum = 0
    for w, v in items:
        tw += w
        vsum += v
    if tw <= W:
        return vsum
    if n > 40:
        pr = _prune(items, W)
        if len(pr) < n:
            items = pr
            n = len(items)
            tw = 0
            vsum = 0
            for w, v in items:
                tw += w
                vsum += v
            if tw <= W:
                return vsum
    bc = vsum.bit_length()
    lc = ((W + 1) * (bc + 1) + 63) // 64
    if n * lc > 20000:
        bc = _frac_bits(items, W)
        lc = ((W + 1) * (bc + 1) + 63) // 64
    bv = (tw + 10 ** 12).bit_length() + 1
    lv = ((vsum + 1) * (bv + 1) + 63) // 64
    cc = n * lc
    cv = n * lv
    if n <= 30 and min(cc, cv) > 200000:
        return _exact30(items, W)
    bitsc = (W + 1) * (bc + 1)
    bitsv = (vsum + 1) * (bv + 1)
    if cc <= cv and bitsc <= 4000000:
        return _cap(items, W, bc)
    if bitsv <= 4000000:
        return _val(items, W, tw, vsum)
    if bitsc <= 4000000:
        return _cap(items, W, bc)
    if n <= 30:
        return _exact30(items, W)
    if W <= 2000000:
        return _cap(items, W, bc)
    if vsum <= 2000000:
        return _val(items, W, tw, vsum)
    best = 0
    cap = W
    for w, v in sorted(items, key=lambda t: t[1] / t[0], reverse=True):
        if w <= cap:
            best += v
            cap -= w
    return best


def main():
    inp = sys.argv[1] if len(sys.argv) > 1 else "/input/" + os.listdir("/input")[0]
    with open(inp, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    p = 1
    t = nums[0]
    out = []
    for _ in range(t):
        n = nums[p]
        W = nums[p + 1]
        p += 2
        if n == 0 or W == 0:
            p += 2 * n
            out.append("0")
            continue
        q = p
        p += 2 * n
        ws = nums[q:q + 2 * n:2]
        vs = nums[q + 1:q + 2 * n:2]
        if sum(ws) <= W:
            out.append(str(sum(vs)))
            continue
        items = [(w, v) for w, v in zip(ws, vs) if w <= W and v > 0]
        out.append(str(_solve(items, W)))
    outp = sys.argv[2] if len(sys.argv) > 2 else "/output/" + os.path.basename(inp)[:-3] + ".out"
    os.makedirs(os.path.dirname(outp), exist_ok=True)
    with open(outp, "w") as fh:
        fh.write("\n".join(out))
        fh.write("\n")


if __name__ == "__main__":
    main()
