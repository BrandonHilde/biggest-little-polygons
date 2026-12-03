"""Largest small polygons (unit diameter, maximal area) with an even number of sides n = 2h + 2.

The diameters form a cycle through n - 1 corners plus one extra diameter from corner p_0 to the last
corner q, and the best polygon is mirror-symmetric.  With p_0 = (0, 0), q = (0, 1) and angles
0 < b_0 < ... < b_{h-1} < pi/2 = b_h, the corners on the cycle are
    p_k = sum_{j<k} (-1)^j (sin b_j, cos b_j)        (k = 0..h),
the rest are mirror images, and the cycle closes when
    sum_{j<h} (-1)^j sin b_j + (-1)^h / 2 = 0.
"""
import mpmath as mp


def corners(b):
    """Right half of the polygon, in order from q down to p_0, for angles b (length h)."""
    h = len(b)
    p = [(mp.mpf(0), mp.mpf(0))]
    for j in range(h):
        s = (-1) ** j
        p.append((p[-1][0] + s * mp.sin(b[j]), p[-1][1] + s * mp.cos(b[j])))
    idx = list(range(1, 2 * h, 2))                    # p_1, p_3, ..., p_{2h-1}
    pts = [(mp.mpf(0), mp.mpf(1))]
    for k in idx:
        pts.append(p[k] if k <= h else (-p[2 * h + 1 - k][0], p[2 * h + 1 - k][1]))
    pts.append(p[0])
    return pts


def area(b):
    pts = corners(b)
    a = mp.mpf(0)
    for (x1, y1), (x2, y2) in zip(pts, pts[1:] + pts[:1]):
        a += x1 * y2 - x2 * y1
    return abs(a)                                      # twice the half = whole polygon


def closure(b):
    h = len(b)
    return sum((-1) ** j * mp.sin(b[j]) for j in range(h)) + mp.mpf((-1) ** h) / 2
