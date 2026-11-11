"""Primary vertex from the SiTarget strip hits alone, no tracks: prototypes scored against the
truth vertex, side by side with the tracker's (ACTSSequentialTracker SiTargetVertices).

    hit_vertex.py <events.npz> [out.json]      (npz from hit_vertex_extract.py)

Every charged particle of the interaction crosses the first planes downstream of the vertex
within a few tenths of a mm of the vertex's transverse position, and spreads out further
downstream. Upstream of it there are only stray hits (back-splash, overlay).

  onset   the most upstream plane holding a group of >= m hits within w mm, confirmed by a
          group in the other view within one pitch downstream; transverse = group median,
          z = that plane minus `back` pitches (the absorber the vertex sits in is upstream)
  conv    z scan: tracklets = hit pairs in consecutive planes of one view (|slope| <= 1.5);
          at a candidate z, the largest number of distinct tracklets whose lines meet within
          w mm; the most upstream z whose score reaches `smin`, refined to the local maximum
  hybrid  onset's plane and transverse position, z from conv inside the pitch upstream of it
  +trk    the tracker's vertex where it lies within one pitch of the hit vertex, else the
          hit vertex

Geometry enters only through the hits: the pitch is the median plane spacing of a view.
"""
import json
import sys

import numpy as np

SLOPE_MAX = 1.5


def s68(x):
    if len(x) < 3:
        return float("nan")
    lo, hi = np.quantile(x, [0.16, 0.84])
    return 0.5 * (hi - lo)


def cluster_hits(h, gap):
    """Adjacent strips of one plane (closer than gap mm) merged into their mean: one particle
    often fires two or three neighbouring strips, which would count as a 'group' of particles."""
    out = []
    for v in (0, 1):
        hv = h[h[:, 0] == v]
        for z in np.unique(hv[:, 1]):
            u = np.sort(hv[hv[:, 1] == z, 2])
            cut = np.flatnonzero(np.diff(u) > gap) + 1
            for part in np.split(u, cut):
                out.append((v, z, part.mean()))
    return np.array(out, float).reshape(-1, 3)


def groups(hv, w):
    """Per plane of one view: (z, n, median u) of its densest group within w mm."""
    out = []
    for z in np.unique(hv[:, 1]):
        u = np.sort(hv[hv[:, 1] == z, 2])
        if len(u) == 0:
            continue
        j = np.searchsorted(u, u + w, side="right")
        k = int(np.argmax(j - np.arange(len(u))))
        out.append((z, j[k] - k, float(np.median(u[k:j[k]]))))
    return out


def onset(h, pitch, m=3, w=1.0, back=0.25):
    g = [groups(h[h[:, 0] == v], w) for v in (0, 1)]
    cands = []
    for v in (0, 1):
        for z, n, c in g[v]:
            if n < m:
                continue
            other = [(z2, c2) for z2, n2, c2 in g[1 - v] if z - 0.5 * pitch <= z2 <= z + pitch and n2 >= m]
            if other:
                z2, c2 = min(other, key=lambda t: abs(t[0] - z))
                cands.append((min(z, z2), v, c, c2))
                break
    if not cands:
        return None
    z, v, c, c2 = min(cands)
    xy = (c, c2) if v == 0 else (c2, c)
    return np.array([xy[0], xy[1], z - back * pitch])


def chain_groups(hv, m, w, m2, dc):
    """Groups of one view (z, c) of >= m hits within w that continue: the view's next plane
    holds >= m2 hits within dc mm of the group's centre. Stray groups upstream of the vertex
    (back-splash, overlay) do not; the interaction's particles stay together for a few planes."""
    zs = np.unique(hv[:, 1])
    out = []
    for k, (z, n, c) in enumerate(groups(hv, w)):
        if n < m:
            continue
        nxt = zs[zs > z + 1e-6]
        if len(nxt) == 0:
            continue
        u = hv[hv[:, 1] == nxt[0], 2]
        if np.sum(np.abs(u - c) <= dc) >= m2:
            out.append((z, c))
    return out


def chain(h, pitch, m=3, w=1.0, m2=2, dc=2.0, back=0.12, xlead=None):
    """Most upstream pair of continuing groups, one per view, within one pitch in z.
    z: the vertex sits in the absorber upstream of an X plane (view 0), `back` pitches before
    it; when the Y group comes first, the X plane before it is the anchor (`xlead`: the
    X-to-next-Y plane spacing, from the hits)."""
    cx = chain_groups(h[h[:, 0] == 0], m, w, m2, dc)
    cy = chain_groups(h[h[:, 0] == 1], m, w, m2, dc)
    best = None
    for zx, ux in cx:
        for zy, uy in cy:
            if abs(zx - zy) > pitch:
                continue
            za = zx if zx <= zy else zy - xlead
            if best is None or za < best[0]:
                best = (za, ux, uy)
    if best is None:
        return None
    return np.array([best[1], best[2], best[0] - back * pitch])


def back_extend(hv, z, c, mb, wb):
    """Step a view's group upstream while the previous plane still holds >= mb hits within wb
    of it: the first plane after the vertex often has too few hits to start a group."""
    zs = np.unique(hv[:, 1])
    while True:
        prev = zs[zs < z - 1e-6]
        if len(prev) == 0:
            return z, c
        u = hv[hv[:, 1] == prev[-1], 2]
        near = u[np.abs(u - c) <= wb]
        if len(near) < mb:
            return z, c
        z, c = prev[-1], float(np.median(near))


def refine_u(hv, z, c, zv, dc, w=0.3):
    """Transverse vertex coordinate of one view: intercepts at zv of the hit pairs between
    the group's plane and the next one (within dc of the group), median of their densest
    cluster; the group's own centre when there are fewer than two pairs."""
    zs = np.unique(hv[:, 1])
    nxt = zs[zs > z + 1e-6]
    if len(nxt) == 0:
        return c
    ua = hv[hv[:, 1] == z, 2]
    ub = hv[hv[:, 1] == nxt[0], 2]
    ua, ub = ua[np.abs(ua - c) <= dc], ub[np.abs(ub - c) <= 2 * dc]
    if len(ua) == 0 or len(ub) == 0:
        return c
    s = (ub[None, :] - ua[:, None]) / (nxt[0] - z)
    a = (ua[:, None] - s * (z - zv)).ravel()
    a = np.sort(a[np.abs(s.ravel()) <= SLOPE_MAX])
    if len(a) < 2:
        return c
    j = np.searchsorted(a, a + w, side="right")
    k = int(np.argmax(j - np.arange(len(a))))
    return float(np.median(a[k:j[k]])) if j[k] - k >= 2 else c


def chain2(h, pitch, m=2, w=1.0, m2=2, dc=2.0, back=0.26, xlead=5.2, mb=2, wb=1.0, refine=True):
    """chain(), each view's group extended upstream (back_extend), the X anchor re-derived,
    and the transverse position refined from the first two planes (refine_u)."""
    hx, hy = h[h[:, 0] == 0], h[h[:, 0] == 1]
    cx = [back_extend(hx, z, c, mb, wb) for z, c in chain_groups(hx, m, w, m2, dc)]
    cy = [back_extend(hy, z, c, mb, wb) for z, c in chain_groups(hy, m, w, m2, dc)]
    best = None
    for zx, ux in cx:
        for zy, uy in cy:
            if abs(zx - zy) > pitch:
                continue
            za = zx if zx <= zy else zy - xlead
            if best is None or za < best[0]:
                best = (za, zx, ux, zy, uy)
    if best is None:
        return None
    za, zx, ux, zy, uy = best
    zv = za - back * pitch
    if refine:
        ux, uy = refine_u(hx, zx, ux, zv, dc), refine_u(hy, zy, uy, zv, dc)
    return np.array([ux, uy, zv])


def activity(hv, z, c, nplanes, dc, cone):
    """Hits of one view in the group's plane and the next nplanes-1, inside a cone from it
    (|u - c| <= dc + cone * dz): a vertex sends several particles on, a stray particle one."""
    zs = np.unique(hv[:, 1])
    zs = zs[zs >= z - 1e-6][:nplanes]
    n = 0
    for zp in zs:
        u = hv[hv[:, 1] == zp, 2]
        n += int(np.sum(np.abs(u - c) <= dc + cone * (zp - z)))
    return n


def chain3(h, pitch, smin=8, frac=0.0, nplanes=3, cone=0.3, m=2, w=1.0, m2=2, dc=2.0,
           back=0.26, xlead=5.2, mb=2, wb=1.0):
    """chain2's candidates (one continuing group per view, within a pitch), kept only when
    their downstream activity (both views) reaches smin and frac of the event's best
    candidate; the most upstream survivor wins."""
    hx, hy = h[h[:, 0] == 0], h[h[:, 0] == 1]
    cx = [back_extend(hx, z, c, mb, wb) for z, c in chain_groups(hx, m, w, m2, dc)]
    cy = [back_extend(hy, z, c, mb, wb) for z, c in chain_groups(hy, m, w, m2, dc)]
    ax = {(z, c): activity(hx, z, c, nplanes, dc, cone) for z, c in cx}
    ay = {(z, c): activity(hy, z, c, nplanes, dc, cone) for z, c in cy}
    cands = []
    for zx, ux in cx:
        for zy, uy in cy:
            if abs(zx - zy) > pitch:
                continue
            za = zx if zx <= zy else zy - xlead
            cands.append((za, ax[(zx, ux)] + ay[(zy, uy)], zx, ux, zy, uy))
    if not cands:
        return None
    smax = max(c[1] for c in cands)
    ok = [c for c in cands if c[1] >= max(smin, frac * smax)]
    if not ok:
        return None
    za, _, zx, ux, zy, uy = min(ok)
    zv = za - back * pitch
    return np.array([refine_u(hx, zx, ux, zv, dc), refine_u(hy, zy, uy, zv, dc), zv])


def xchain(h, pitch, m=2, w=1.0, m2=2, dc=4.0, back=0.26, mb=2, wb=1.0, ywin=(1.0, 1.0),
           refine=True):
    """chain2 anchored on the X view: the absorber sits upstream of the X planes only, so the
    vertex is `back` pitches before the most upstream continuing X group that has a Y group
    within ywin pitches (upstream, downstream). A Y group may precede the vertex: slow
    fragments go backwards into the Y plane just upstream, so it never sets z."""
    hx, hy = h[h[:, 0] == 0], h[h[:, 0] == 1]
    cx = [back_extend(hx, z, c, mb, wb) for z, c in chain_groups(hx, m, w, m2, dc)]
    cy = [back_extend(hy, z, c, mb, wb) for z, c in chain_groups(hy, m, w, m2, dc)]
    best = None
    for zx, ux in cx:
        for zy, uy in cy:
            if zx - ywin[0] * pitch <= zy <= zx + ywin[1] * pitch:
                if best is None or zx < best[0] or (zx == best[0] and abs(zy - zx) < abs(best[2] - zx)):
                    best = (zx, ux, zy, uy)
    if best is None:
        return None
    zx, ux, zy, uy = best
    zv = zx - back * pitch
    if not refine:
        return np.array([ux, uy, zv])
    return np.array([refine_u(hx, zx, ux, zv, dc), refine_u(hy, zy, uy, zv, dc), zv])


def with_tracker_xy(vh, vt, pitch, rmax=2.0):
    """Hit vertex z, the tracker's transverse position where the two agree (z within a pitch,
    transverse within rmax mm); the tracker vertex alone where there is no hit vertex."""
    if vh is None:
        return None if np.isnan(vt).any() else vt
    if not np.isnan(vt).any() and abs(vt[2] - vh[2]) < pitch and np.hypot(*(vt[:2] - vh[:2])) < rmax:
        return np.array([vt[0], vt[1], vh[2]])
    return vh


def tracklets(hv):
    zs = np.unique(hv[:, 1])
    T = []
    for a, b in zip(zs[:-1], zs[1:]):
        ua, ub = hv[hv[:, 1] == a, 2], hv[hv[:, 1] == b, 2]
        if len(ua) == 0 or len(ub) == 0:
            continue
        s = (ub[None, :] - ua[:, None]) / (b - a)
        ia, ib = np.nonzero(np.abs(s) <= SLOPE_MAX)
        T.append(np.stack([np.full(len(ia), a), ua[ia], s[ia, ib], ia + 1e6 * a], 1))
    T = np.concatenate(T) if T else np.zeros((0, 4))
    return T[np.argsort(T[:, 0])]


def conv_score(T, zv, reach, w):
    """(distinct first hits meeting within w, their median intercept) at zv."""
    lo, hi = np.searchsorted(T[:, 0], [zv + 1e-6, zv + reach], side="left")
    t = T[lo:hi]
    if len(t) < 2:
        return 0, np.nan
    a = t[:, 1] - t[:, 2] * (t[:, 0] - zv)
    o = np.argsort(a)
    a, ids = a[o], t[o, 3]
    j = np.searchsorted(a, a + w, side="right")
    best, k = 0, 0
    for i in range(len(a)):
        if j[i] - i <= best:
            continue
        n = len(np.unique(ids[i:j[i]]))
        if n > best:
            best, k = n, i
    return best, float(np.median(a[k:j[k]]))


def conv(h, pitch, zlo, zhi, w=0.5, smin=4, layers=2, step=1.0, window=None):
    if len(h) == 0:
        return None
    T = [tracklets(h[h[:, 0] == v]) for v in (0, 1)]
    reach = layers * pitch
    z0 = max(zlo, h[:, 1].min() - pitch) if window is None else window[0]
    z1 = min(zhi, h[:, 1].max()) if window is None else window[1]
    best = None
    for zv in np.arange(z0, z1, step):
        sx, cx = conv_score(T[0], zv, reach, w)
        sy, cy = conv_score(T[1], zv, reach, w)
        if sx == 0 or sy == 0:
            continue
        s = sx + sy
        if window is not None:
            if best is None or s > best[0]:
                best = (s, np.array([cx, cy, zv]))
            continue
        if s >= smin:
            # refine to the local maximum within one pitch downstream
            loc = (s, np.array([cx, cy, zv]))
            for z2 in np.arange(zv + step, zv + pitch, step):
                s2x, c2x = conv_score(T[0], z2, reach, w)
                s2y, c2y = conv_score(T[1], z2, reach, w)
                if s2x and s2y and s2x + s2y > loc[0]:
                    loc = (s2x + s2y, np.array([c2x, c2y, z2]))
            return loc[1]
    return None if best is None else best[1]


def hybrid(h, pitch, zlo, zhi, **kw):
    v = onset(h, pitch, **{k: kw[k] for k in ("m", "w") if k in kw})
    if v is None:
        return None
    zp = v[2] + 0.25 * pitch
    c = conv(h, pitch, zlo, zhi, w=0.5, layers=2, step=0.5, window=(zp - pitch, zp))
    if c is None:
        return v
    return np.array([v[0], v[1], c[2]])


def with_tracker(vh, vt, pitch):
    if vh is None:
        return None if np.isnan(vt).any() else vt
    if not np.isnan(vt).any() and abs(vt[2] - vh[2]) < pitch:
        return vt
    return vh


def score(name, D, N):
    D = np.array(D).reshape(-1, 3)
    r = dict(method=name, found=len(D) / N,
             dz1=float(np.sum(np.abs(D[:, 2]) < 1) / N), dz5=float(np.sum(np.abs(D[:, 2]) < 5) / N),
             dr05=float(np.sum(np.hypot(D[:, 0], D[:, 1]) < 0.5) / N),
             s68z=s68(D[:, 2]), s68x=s68(D[:, 0]), s68y=s68(D[:, 1]),
             medz=float(np.median(D[:, 2])) if len(D) else float("nan"))
    print(f"{name:34s} found {r['found']:.2f}  |dz|<1 {r['dz1']:.2f}  <5 {r['dz5']:.2f}  "
          f"dr<0.5 {r['dr05']:.2f}  dz med/s68 {r['medz']:6.2f}/{r['s68z']:6.2f}  "
          f"s68 dx {r['s68x']:5.2f} dy {r['s68y']:5.2f}", flush=True)
    return r


def main():
    d = np.load(sys.argv[1])
    H, off, truth, trk = d["hits"], d["offsets"], d["truth"], d["tracker"]
    zlo, zhi = d["zrange"]
    N = len(truth)
    z0 = np.unique(H[H[:, 0] == 0, 1])
    pitch = float(np.median(np.diff(z0)))
    print(f"{N} SiTarget-vertex events, pitch {pitch:.2f} mm")
    z1 = np.unique(H[H[:, 0] == 1, 1])
    # X plane -> next Y plane spacing
    xlead = float(np.median([z1[z1 > z][0] - z for z in z0 if np.any(z1 > z)]))
    print(f"X -> next Y plane {xlead:.2f} mm")
    methods = {"tracker (rwv2)": lambda h, t: None if np.isnan(t).any() else t}
    for m in (2, 3, 4):
        for dc in (1.0, 2.0, 4.0):
            methods[f"chain m{m} dc{dc}"] = lambda h, t, m=m, dc=dc: chain(h, pitch, m=m, dc=dc, xlead=xlead)
    for back in (0.0, 0.06, 0.18):
        methods[f"chain m3 dc2.0 back{back}"] = lambda h, t, b=back: chain(h, pitch, back=b, xlead=xlead)
    methods["chain m3 dc2.0 +trk"] = lambda h, t: with_tracker(chain(h, pitch, xlead=xlead), t, pitch)
    for back in (0.22, 0.26, 0.30):
        methods[f"chain m2 dc2.0 back{back}"] = lambda h, t, b=back: chain(h, pitch, m=2, back=b, xlead=xlead)
    for mb, wb in ((2, 1.0), (2, 2.0), (1, 0.5), (3, 1.0)):
        methods[f"chain2 mb{mb} wb{wb}"] = lambda h, t, mb=mb, wb=wb: chain2(h, pitch, xlead=xlead, mb=mb, wb=wb)
    methods["chain2 mb2 wb1.0 norefine"] = lambda h, t: chain2(h, pitch, xlead=xlead, refine=False)
    methods["chain2 m3 mb2 wb1.0"] = lambda h, t: chain2(h, pitch, m=3, xlead=xlead)
    methods["chain2 dc4 mb2 wb1.0"] = lambda h, t: chain2(h, pitch, dc=4.0, xlead=xlead)
    methods["chain2 mb2 wb1.0 +trk"] = lambda h, t: with_tracker(chain2(h, pitch, xlead=xlead), t, pitch)
    for gap in (0.1, 0.2, 0.4):
        methods[f"clu{gap} chain2"] = lambda h, t, g=gap: chain2(cluster_hits(h, g), pitch, xlead=xlead)
        methods[f"clu{gap} chain2 dc4"] = lambda h, t, g=gap: chain2(cluster_hits(h, g), pitch, dc=4.0, xlead=xlead)
    methods["clu0.2 chain2 m3"] = lambda h, t: chain2(cluster_hits(h, 0.2), pitch, m=3, xlead=xlead)
    methods["clu0.2 chain2 m2 m2_3"] = lambda h, t: chain2(cluster_hits(h, 0.2), pitch, m2=3, xlead=xlead)
    methods["clu0.2 chain2 +trk"] = lambda h, t: with_tracker(chain2(cluster_hits(h, 0.2), pitch, xlead=xlead), t, pitch)
    for smin, frac in ((0, 0.0), (6, 0.0), (8, 0.0), (12, 0.0), (16, 0.0), (0, 0.2), (0, 0.4), (8, 0.3)):
        methods[f"chain3 smin{smin} frac{frac}"] = \
            lambda h, t, s=smin, f=frac: chain3(h, pitch, smin=s, frac=f, xlead=xlead)
    for npl, cone in ((2, 0.3), (5, 0.3), (3, 0.15), (3, 0.6)):
        methods[f"chain3 smin8 np{npl} cone{cone}"] = \
            lambda h, t, n=npl, c=cone: chain3(h, pitch, smin=8, nplanes=n, cone=c, xlead=xlead)
    methods["chain3 smin8 dc4"] = lambda h, t: chain3(h, pitch, smin=8, dc=4.0, xlead=xlead)
    methods["chain3 smin8 +trk"] = lambda h, t: with_tracker(chain3(h, pitch, smin=8, xlead=xlead), t, pitch)
    methods["xchain"] = lambda h, t: xchain(h, pitch)
    methods["xchain dc2"] = lambda h, t: xchain(h, pitch, dc=2.0)
    methods["xchain norefine"] = lambda h, t: xchain(h, pitch, refine=False)
    methods["xchain +trk"] = lambda h, t: with_tracker(xchain(h, pitch), t, pitch)
    methods["xchain +trk-xy r2"] = lambda h, t: with_tracker_xy(xchain(h, pitch), t, pitch, 2.0)
    methods["xchain +trk-xy r5"] = lambda h, t: with_tracker_xy(xchain(h, pitch), t, pitch, 5.0)
    for m in (2, 3, 4):
        for w in (0.5, 1.0, 2.0):
            methods[f"onset m{m} w{w}"] = lambda h, t, m=m, w=w: onset(h, pitch, m=m, w=w)
    for smin in (4, 6, 8):
        methods[f"conv smin{smin}"] = lambda h, t, s=smin: conv(h, pitch, zlo, zhi, smin=s)
    methods["hybrid m3 w1"] = lambda h, t: hybrid(h, pitch, zlo, zhi, m=3, w=1.0)
    methods["hybrid m2 w1"] = lambda h, t: hybrid(h, pitch, zlo, zhi, m=2, w=1.0)
    methods["onset m3 w1 +trk"] = lambda h, t: with_tracker(onset(h, pitch, m=3, w=1.0), t, pitch)
    methods["hybrid m3 w1 +trk"] = lambda h, t: with_tracker(hybrid(h, pitch, zlo, zhi, m=3, w=1.0), t, pitch)
    only = set(sys.argv[3].split(",")) if len(sys.argv) > 3 else None
    res = []
    for name, f in methods.items():
        if only and not any(name.startswith(o) for o in only):
            continue
        D = []
        for e in range(N):
            v = f(H[off[e]:off[e + 1]], trk[e])
            if v is not None:
                D.append(v - truth[e])
        res.append(score(name, D, N))
    if len(sys.argv) > 2 and sys.argv[2]:
        json.dump(dict(n_events=N, pitch=pitch, results=res), open(sys.argv[2], "w"), indent=1)


if __name__ == "__main__":
    main()
