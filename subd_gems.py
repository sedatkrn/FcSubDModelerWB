# -*- coding: utf-8 -*-
# SubD Modeler - gemstone cuts as polyhedra (points + flat facets)
# Copyright (c) 2026 Sedat Kuran - MIT License (see LICENSE)
#
# Degerli tas kesimleri. Yalniz numpy: FreeCAD gerektirmez. Eksenler: Z yukari (tabla), kusak (girdle) z = 0'da, X boy
# (Length), Y en (Width). Olculer mm; oranlar enin yuzdesi (GIA'daki gibi), acilar tabla duzlemine gore derece.
import math

import numpy as np

# Kesim -> (aile, varsayilan degerler). Aile, hangi alanlarin panelde gorunecegini de belirler (FIELDS).
CUTS = {
    "Point cut": ("point", {"Ratio": 1.0, "Crown angle": 54.74, "Pavilion angle": 54.74}),
    "Table cut": ("step", {"Ratio": 1.0, "Table": 55.0, "Crown angle": 50.0, "Pavilion angle": 50.0, "Girdle": 2.0,
                           "Culet": 10.0}),
    "Old single cut": ("step", {"Ratio": 1.0, "Table": 55.0, "Crown angle": 42.0, "Pavilion angle": 45.0,
                                "Girdle": 3.0, "Culet": 10.0}),
    "Mazarin cut": ("double", {"Ratio": 1.0, "Table": 50.0, "Crown angle": 40.0, "Pavilion angle": 43.0,
                               "Girdle": 3.0, "Culet": 10.0}),
    "Peruzzi cut": ("brilliant", {"Ratio": 1.0, "Table": 48.0, "Crown angle": 40.0, "Pavilion angle": 42.0,
                                  "Girdle": 4.0, "Culet": 8.0, "Star length": 45.0, "Lower half": 60.0}),
    "Old European cut": ("brilliant", {"Ratio": 1.0, "Table": 48.0, "Crown angle": 40.0, "Pavilion angle": 41.0,
                                       "Girdle": 3.0, "Culet": 8.0, "Star length": 45.0, "Lower half": 58.0}),
    "Round brilliant": ("brilliant", {"Ratio": 1.0, "Table": 53.0, "Crown angle": 34.5, "Pavilion angle": 40.75,
                                      "Girdle": 3.0, "Culet": 0.0, "Star length": 50.0, "Lower half": 77.0}),
    "Oval brilliant": ("brilliant", {"Ratio": 1.35, "Table": 56.0, "Crown angle": 35.0, "Pavilion angle": 40.75,
                                     "Girdle": 3.0, "Culet": 0.0, "Star length": 50.0, "Lower half": 77.0}),
    "Emerald cut": ("step", {"Ratio": 1.4, "Table": 62.0, "Crown angle": 38.0, "Pavilion angle": 44.0, "Girdle": 3.0,
                             "Culet": 0.0}),
}
_STEPS = {"Table cut": (1, 0.0), "Old single cut": (1, 0.50), "Emerald cut": (3, 0.30)}   # basamak, kesik kose / yari en
_CUSHION = {"Peruzzi cut": 2.5}         # kusak dis hatti: ust elips ussu (2 = daire)
_GIRDLE_SEGS = 4                        # brilliant: her yarim yuzun kusaktaki parcasi (4 -> 64 kenarli kusak)

# Alan: (en az, en cok, adim, birim)
LIMITS = {"Table": (20.0, 85.0, 1.0, " %"), "Crown angle": (10.0, 65.0, 0.5, "°"),
          "Pavilion angle": (20.0, 65.0, 0.25, "°"), "Girdle": (0.0, 20.0, 0.5, " %"), "Culet": (0.0, 30.0, 1.0, " %"),
          "Star length": (20.0, 80.0, 5.0, " %"), "Lower half": (20.0, 92.0, 1.0, " %")}


def fields(cut):
    """Panelde gosterilecek oran alanlari (Width / Length disinda)."""
    return [n for n in CUTS[cut][1] if n != "Ratio"]


class _Mesh:
    """Yuzleri nokta koordinatlariyla toplar: ayni yerdeki noktalar birlesir, cokmus (2 noktali) yuzler atilir."""

    def __init__(self, tol):
        self.tol, self.index, self.V, self.F = tol, {}, [], []

    def _id(self, p):
        k = tuple(int(round(float(c) / self.tol)) for c in p)
        if k not in self.index:
            self.index[k] = len(self.V)
            self.V.append([float(c) for c in p])
        return self.index[k]

    def add(self, *pts):
        f = [self._id(p) for p in pts]
        f = [v for i, v in enumerate(f) if v != f[i - 1]]
        if len(f) >= 3 and len(set(f)) == len(f):
            self.F.append(f)


def _z(p, z):
    return np.array([p[0], p[1], z])


def _step(m, cut, v, b, r):
    """Basamakli kesimler: paralel kenarli halkalar (dort kenar + 45 derece kesik koseler)."""
    n, corner = _STEPS.get(cut, (1, 0.0))
    a = b * r

    def ring(k):                                           # kusaktan k orani kadar iceri (1: en eksende sifir)
        A, B, c = a - b * k, b * (1 - k), corner * b * (1 - k)
        return [np.array(p) for p in ((A, B - c), (A - c, B), (c - A, B), (-A, B - c), (-A, c - B), (c - A, -B),
                                      (A - c, -B), (A, c - B))]

    def side(top, ang, end, z0, sign):
        """Kusaktan sona dogru basamaklar; her basamak oncekinden yatik (ortadaki, panelde yazan aci)."""
        out = [(ring(0.0), z0)]
        for i in range(n):
            t = math.radians(min(max(ang + ((n - 1) / 2.0 - i) * 6.0, 5.0), 80.0))
            z0 += sign * b * end / n * math.tan(t)
            out.append((ring(end * (i + 1) / n), z0))
        return out
    g = v.get("Girdle", 0.0) / 100.0 * b                   # yari kalinlik (en = 2 b)
    crown = side(True, v["Crown angle"], 1 - v.get("Table", 0.0) / 100.0, g, 1.0)
    pav = side(False, v["Pavilion angle"], 1 - v.get("Culet", 0.0) / 100.0, -g, -1.0)
    rows = pav[::-1] + crown                               # alttan uste
    for (p, zp), (q, zq) in zip(rows, rows[1:]):
        for i in range(8):
            j = (i + 1) % 8
            m.add(_z(p[i], zp), _z(p[j], zp), _z(q[j], zq), _z(q[i], zq))
    m.add(*[_z(p, crown[-1][1]) for p in crown[-1][0]])
    m.add(*[_z(p, pav[-1][1]) for p in pav[-1][0][::-1]])


def _double(m, v, b):
    """Mazarin (cift kesim): tabla + 8 ana + 8 kose yuzu, altta ayni; kosesi kesik kareye yakin sekizgen kusak."""
    th = math.radians(27.0)
    R = b / math.cos(th)
    M = [np.array([R * math.cos(k * math.pi / 2 + s * th), R * math.sin(k * math.pi / 2 + s * th)])
         for k in range(4) for s in (-1, 1)]               # M[i], M[i+1]: i. ana yuzun kusak kenari
    apo = [b if i % 2 == 0 else R * math.cos(math.pi / 4 - th) for i in range(8)]
    az = [i * math.pi / 4 for i in range(8)]
    g = v["Girdle"] / 100.0 * b

    def half(ratio, ang, sign):
        T = [np.array([math.cos(t), math.sin(t)]) * d * ratio for t, d in zip(az, apo)]
        zt = sign * (g + b * (1 - ratio) * math.tan(math.radians(ang)))
        out = [[_z(T[i], zt) for i in range(8)]]
        for i in range(8):
            j = (i + 1) % 8
            out.append([_z(T[i], zt), _z(M[i], sign * g), _z(M[j], sign * g)])           # ana yuz
            out.append([_z(T[i], zt), _z(M[j], sign * g), _z(T[j], zt)])                 # kose yuzu
        for f in out:
            m.add(*(f if sign > 0 else f[::-1]))
    half(v["Table"] / 100.0, v["Crown angle"], 1.0)
    half(max(v["Culet"], 2.0) / 100.0, v["Pavilion angle"], -1.0)
    for i in range(8):
        j = (i + 1) % 8
        m.add(_z(M[i], -g), _z(M[j], -g), _z(M[j], g), _z(M[i], g))


def _brilliant(m, cut, v, b):
    """Brilliant: 1 tabla, 8 yildiz, 8 ana (bezel), 16 ust yarim; altta 16 alt yarim, 8 ana, kulet. Ana yuzlerin
    duzlemleri tepede bulusan bir piramit olusturur; yildiz ve yarim yuzler bu piramidin sirtlarindan gecer. Kusak
    silindirik: yarim yuzler onu gercek taslardaki gibi tirtikli keser."""
    p = _CUSHION.get(cut, 2.0)

    def girdle(t):
        c, s = math.cos(t), math.sin(t)
        return np.array([c, s]) * b / (abs(c) ** p + abs(s) ** p) ** (1.0 / p)
    q = math.pi / 4
    G = [girdle(i * q) for i in range(8)]

    def half(ang, inner):
        """Tepesi z = H'de olan piramit: sirt k (k ile k + 1 arasi) icin s -> nokta (s = 0 tepe, 1 kusak)."""
        H = b * math.tan(math.radians(ang))
        apex = np.array([0.0, 0.0, H])
        N = [np.cross([-math.sin(i * q), math.cos(i * q), 0.0], _z(G[i], 0.0) - apex) for i in range(8)]
        D = [np.cross(N[i], N[(i + 1) % 8]) for i in range(8)]
        D = [d * (-H / d[2]) for d in D]
        return H, apex, D
    H, apex, D = half(v["Crown angle"], None)
    t = v["Table"] / 100.0
    T = [_z(g * t, H * (1 - t)) for g in G]
    S = []
    for i in range(8):
        mid = np.linalg.norm((T[i] + T[(i + 1) % 8])[:2]) / 2
        far = np.linalg.norm(girdle((i + 0.5) * q))
        rad = mid + v["Star length"] / 100.0 * (far - mid)
        full = np.linalg.norm(D[i][:2])
        S.append(apex + D[i] * max(rad / full, 1.0 - (1.0 - t) * 0.97))                  # hep tablanin altinda
    Hp, apexp, Dp = half(v["Pavilion angle"], None)
    cu = v["Culet"] / 100.0
    low = []
    for i in range(8):
        far = np.linalg.norm(girdle((i + 0.5) * q))
        rad = (1 - v["Lower half"] / 100.0) * far
        low.append(apexp + Dp[i] * max(rad / np.linalg.norm(Dp[i][:2]), 1.0 - (1.0 - cu) * 0.97))   # kuletin ustunde
    C = [apexp + d * cu for d in Dp]

    # kusak: her yarim yuzun duzlemi silindiri keser; ortada en ince oldugundan kalinlik gerekirse artar
    n = _GIRDLE_SEGS

    def arc(A, i, s):
        """i. ana yonden (s = 0 / 1: sag / sol yarim) kusak noktalari ve A'dan gecen duzlemdeki yukseklikleri."""
        t0, t1 = (i * q, (i + 0.5) * q) if s == 0 else ((i + 0.5) * q, (i + 1) * q)
        g0, g1 = girdle(t0), girdle(t1)
        nn = np.cross(_z(g1 - g0, 0.0), A - _z(g0, 0.0))
        pts = [girdle(t0 + (t1 - t0) * k / n) for k in range(n + 1)]
        return [(x, -float((nn[:2] * (x - g0)).sum()) / nn[2]) for x in pts]
    up = [[arc(S[i], i, s) for s in (0, 1)] for i in range(8)]
    dn = [[arc(low[i], i, s) for s in (0, 1)] for i in range(8)]
    need = max(-(a[1] + c[1]) for u, d in zip(up, dn) for x, y in zip(u, d) for a, c in zip(x, y))
    g = max(v["Girdle"] / 100.0 * 2 * b, need + 0.004 * 2 * b)
    v["Girdle"] = round(g / (2 * b) * 100.0, 3)
    g = g / 2
    up_z = lambda P: P + np.array([0, 0, g])
    dn_z = lambda P: np.array([P[0], P[1], -P[2] - g])
    m.add(*[up_z(x) for x in T])
    m.add(*[dn_z(x) for x in C[::-1]])
    for i in range(8):
        h, j = i - 1, (i + 1) % 8
        G0 = _z(G[i], 0.0)
        m.add(up_z(T[i]), up_z(S[i]), up_z(T[j]))                                        # yildiz
        m.add(up_z(T[i]), up_z(S[h]), up_z(G0), up_z(S[i]))                              # bezel
        m.add(dn_z(G0), dn_z(low[h]), dn_z(C[h]), dn_z(C[i]), dn_z(low[i]))              # alt ana
        for s in (0, 1):
            u = [up_z(_z(x, z)) for x, z in up[i][s]]
            d = [dn_z(_z(x, z)) for x, z in dn[i][s]]
            m.add(up_z(S[i]), *u)                                                        # ust yarim
            m.add(dn_z(low[i]), *d[::-1])                                                # alt yarim
            for k in range(n):
                m.add(d[k], d[k + 1], u[k + 1], u[k])                                    # kusak


def build(cut, width, length, values):
    """(noktalar n x 3, yuzler, duzeltilmis degerler). Yuzler duz ve disari bakar."""
    v = dict(values)
    for n in fields(cut):
        lo, hi = LIMITS[n][:2]
        v[n] = min(max(float(v.get(n, CUTS[cut][1][n])), lo), hi)
    b, r = width / 2.0, length / width
    m = _Mesh(1e-6 * width)
    fam = CUTS[cut][0]
    if fam in ("step", "point"):
        _step(m, cut, v, b, r)                             # boy uzarken koseler 45 derece kalir
        V = np.array(m.V)
    else:
        if fam == "double":
            v["Culet"] = max(v["Culet"], 2.0)
            _double(m, v, b)
        else:
            _brilliant(m, cut, v, b)
        V = np.array(m.V) * (r, 1.0, 1.0)
    return V, m.F, v


def volume(V, F):
    c = V.mean(0)
    return sum(float(np.dot(V[f[0]] - c, np.cross(V[f[i]] - c, V[f[i + 1]] - c))) / 6.0
               for f in F for i in range(1, len(f) - 1))


def carat(V, F, density=3.52):
    """Tahmini karat: hacim (mm3) x ozgul agirlik (g/cm3, elmas 3.52); 1 ct = 0.2 g."""
    return volume(V, F) * density / 1000.0 / 0.2
