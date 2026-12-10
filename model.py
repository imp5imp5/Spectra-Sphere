# model.py - exact integer model of the anti-aliased ray tracer (v3).
#
# Shared by gen.py (builds the tables the Z80 code reads) and verify.py
# (compares the emulator's screen with this model byte for byte).
#
# Geometry (4.4 fixed point, as in v1/v2): camera at (0, 32, 0), ray
# D = (dx, dy, 64).  Rays are traced on a 64x48 grid, 2x2 per 8x8 cell,
# i.e. one ray per 4x4 pixels:  sample (j, i): dx = 2j - 64, dy = 48 - 2i.
# Sphere: centre C, L = O - C, Q = |L|^2 - r^2,
#   s = L.D,  K = |D|^2,  disc = s^2 - K*Q   (hit <=> disc >= 0)
# disc is quadratic in j and i, so the Z80 walks it with finite
# differences (two 32-bit adds per ray).  The sphere never reaches the
# plane and lies in front of the camera, so a hit is always visible over
# the plane and always has s < 0.
#
# Edge cells (coarse mask 1..14) are refined to 2x2 pixels: 16 rays at
# pixel offsets (2p+1, 2q+1), in doubled ray coordinates
#   dx2 = 8cx + 2p - 129, dy2 = 97 - 8cy - 2q, dz2 = 128  (disc2 = 4*disc).
# The Z80 walks them by finite differences anchored at the cell's BR coarse
# ray (see refine_mask); fine mask bit q*4+p.
#
# Shading (once per covered cell, at its first covered sample in the
# order TL, TR, BL, BR):
#   root = fsqrt(disc), num = -s - root = t*K,
#   n.Lt = L.Lt + t*(D.Lt) = LLt + sgn(G) * ((num*|G|) >> 6),
#   G = round(64 * D.Lt / K) for the cell centre ray (table, 768 bytes),
#   v = clamp((n.Lt * M) >> 8, -32, 31) ~ 30*cos,  id = base + v + 32.
import math

W, H = 32, 24
SW, SH = 64, 48                     # sample grid
DZ, CAMY = 64, 32
LDX, LDY, LDZ = -53, 97, -65        # light direction * 128
ORB, Z0 = 28, 68
# (phase offset, y0, radius, M, ramp base)
SPHERES = [(0, 24, 20, 3, 0), (128, 32, 12, 5, 64)]
assert all(sp[3] in (3, 5) for sp in SPHERES)     # Z80 multiplies by shifts
NPH = 128                           # orbit phases: ph = (THETA >> 1) & 127

SIN = [round(127 * math.sin(i * math.pi / 128)) for i in range(64)]
COS = [round(127 * math.cos(i * math.pi / 128)) for i in range(64)]


def sph_trig(theta, off):
    a = (theta + off) & 255
    i, q = a & 63, a >> 6
    if q == 0:   return SIN[i], COS[i]
    if q == 1:   return COS[i], -SIN[i]
    if q == 2:   return -SIN[i], -COS[i]
    return -COS[i], SIN[i]


def scaled(v):                       # (ORB*v)>>7 rounded toward zero
    return (ORB * v) >> 7 if ORB * v >= 0 else -((ORB * -v) >> 7)


def sphere(ph, si):
    off, y0, rad, M, base = SPHERES[si]
    s, c = sph_trig(ph * 2, off)
    Cx, Cz = scaled(c), Z0 + scaled(s)
    Lx, Ly, Lz = -Cx, CAMY - y0, -Cz
    return dict(Cx=Cx, Cy=y0, Cz=Cz, Lx=Lx, Ly=Ly, Lz=Lz, r=rad,
                Q=Lx * Lx + Ly * Ly + Lz * Lz - rad * rad, M=M, base=base,
                LLt=Lx * LDX + Ly * LDY + Lz * LDZ)


def sample_ray(j, i):
    return 2 * j - 64, 48 - 2 * i


def s_of(sp, j, i):
    dx, dy = sample_ray(j, i)
    return sp['Lx'] * dx + sp['Ly'] * dy + sp['Lz'] * DZ


def disc_of(sp, j, i):
    dx, dy = sample_ray(j, i)
    s = sp['Lx'] * dx + sp['Ly'] * dy + sp['Lz'] * DZ
    return s * s - (dx * dx + dy * dy + DZ * DZ) * sp['Q']


def cell_G(cx, cy):
    dx, dy = 4 * cx - 63, 47 - 4 * cy
    K = dx * dx + dy * dy + DZ * DZ
    dl = dx * LDX + dy * LDY + DZ * LDZ
    return (128 * dl + K) // (2 * K)            # round(64*dl/K)


GTAB = [cell_G(cx, cy) for cy in range(H) for cx in range(W)]
assert all(-127 <= g <= 127 for g in GTAB)

# fsqrt: normalise x to 0x4000..0xFFFF in steps of 4, look up the top byte
SQT = [0] * 256
for h in range(64, 256):
    SQT[h] = math.isqrt(h * 256 + 128)
assert max(SQT) <= 255


def fsqrt(x):
    assert 0 <= x < 1 << 24
    if x == 0:
        return 0
    e = 0
    while x >= 0x10000:
        x >>= 2
        e += 1
    while x < 0x4000:
        x <<= 2
        e -= 1
    r = SQT[x >> 8]
    return r << e if e >= 0 else r >> -e


def shade(sp, s, disc, G):
    root = fsqrt(disc)
    num = -s - root
    assert 0 <= num < 0x4000, num
    t = (num * abs(G)) >> 6
    if G < 0:
        t = -t
    nlt = sp['LLt'] + t
    prod = nlt * sp['M']
    assert -32768 <= prod < 32768, prod
    v = max(-32, min(31, prod >> 8))
    return sp['base'] + v + 32


def disc2_of(sp, cx, cy, p, q):
    dx2, dy2 = 8 * cx + 2 * p - 129, 97 - 8 * cy - 2 * q
    s2 = sp['Lx'] * dx2 + sp['Ly'] * dy2 + sp['Lz'] * 128
    return s2 * s2 - (dx2 * dx2 + dy2 * dy2 + 16384) * sp['Q']


def fine_mask(sp, cx, cy):
    m = 0
    for q in range(4):
        for p in range(4):
            if disc2_of(sp, cx, cy, p, q) >= 0:
                m |= 1 << (q * 4 + p)
    return m


def bbox(sp):
    xs, ys = [], []
    for i in range(SH):
        for j in range(SW):
            if disc_of(sp, j, i) >= 0:
                assert s_of(sp, j, i) < 0
                xs.append(j >> 1)
                ys.append(i >> 1)
    if not xs:
        return None
    return min(xs), max(xs), min(ys), max(ys)


def trace(ph):
    """Per sphere: coarse masks[768] (bit TL=1 TR=2 BL=4 BR=8), shade ids
    and 16-bit fine masks (0xFFFF for full cells, refined for edge cells)."""
    out = []
    for si in range(2):
        sp = sphere(ph, si)
        m = [0] * 768
        sh = [0] * 768
        bb = bbox(sp)
        if bb:
            xlo, xhi, ylo, yhi = bb
            for i in range(2 * ylo, 2 * yhi + 2):
                for j in range(2 * xlo, 2 * xhi + 2):
                    d = disc_of(sp, j, i)
                    if d < 0:
                        continue
                    c = (i >> 1) * 32 + (j >> 1)
                    bit = (1 << (j & 1)) << (2 * (i & 1))
                    if m[c] == 0:
                        sh[c] = shade(sp, s_of(sp, j, i), d, GTAB[c])
                    m[c] |= bit
        fm = [0] * 768
        for c in range(768):
            if m[c] == 15:
                fm[c] = 0xFFFF
            elif m[c]:
                fm[c] = fine_mask(sp, c & 31, c >> 5)
        out.append((m, sh, fm))
    return out


def t_exact(sp, j, i):
    dx, dy = sample_ray(j, i)
    K = dx * dx + dy * dy + DZ * DZ
    s = s_of(sp, j, i)
    return (-s - math.sqrt(max(disc_of(sp, j, i), 0))) / K


def near_sphere(ph):
    """Index of the sphere in front wherever both are hit; checked exact."""
    sps = [sphere(ph, 0), sphere(ph, 1)]
    order = set()
    for i in range(SH):
        for j in range(SW):
            if disc_of(sps[0], j, i) >= 0 and disc_of(sps[1], j, i) >= 0:
                order.add(0 if t_exact(sps[0], j, i) < t_exact(sps[1], j, i) else 1)
    assert len(order) <= 1, (ph, order)
    if order:
        return order.pop()
    # no overlap: any choice is exact; use the nearer centre
    return 0 if sps[0]['Q'] + sps[0]['r'] ** 2 <= sps[1]['Q'] + sps[1]['r'] ** 2 else 1


def cell_states(ph):
    """(top id, fine mask, under id) per cell, as COMPOSE computes them."""
    (m0, s0, f0), (m1, s1, f1) = trace(ph)
    n = near_sphere(ph)
    M, S, F = (m0, m1), (s0, s1), (f0, f1)
    f = 1 - n
    out = []
    for c in range(768):
        mn, mf = M[n][c], M[f][c]
        if mn:
            top, mask = S[n][c], F[n][c]
            under = S[f][c] if (mf & ~mn & 15) else 0xFF
        elif mf:
            top, mask, under = S[f][c], F[f][c], 0xFF
        else:
            top, mask, under = 0xFF, 0, 0xFF
        if mask == 0xFFFF:
            under = 0xFF
        out.append((top, mask, under))
    return out


# ---- screen composition ----
# fine-mask nibble (one fine row, bit p = pixels 2p, 2p+1) -> pixel byte
EXP = [sum(0xC0 >> (2 * p) for p in range(4) if n & (1 << p)) for n in range(16)]


def mask_rows(mask):
    """16-bit fine mask -> 8 pixel-row masks."""
    return [EXP[(mask >> (4 * (r >> 1))) & 15] for r in range(8)]


def norm_col(c):                     # colour|bright<<6, black ignores bright
    return 0 if (c & 7) == 0 else (c & 0x47)


def compose_cell(state, c, bg, pat, ramp, bgdom):
    """Returns (attr, 8 pixel bytes) for cell c."""
    top, mask, under = state
    cx, cy = c & 31, c >> 5
    base = ((cy & 0x18) << 8) | ((cy & 7) << 5) | cx
    bg_bytes = [bg[base + r * 256] for r in range(8)]
    if top == 0xFF:
        return bg[6144 + c], bg_bytes
    a, lvl, dom = ramp[top * 4], ramp[top * 4 + 1], ramp[top * 4 + 2]
    if mask == 0xFFFF:
        return a, list(pat[lvl * 8:lvl * 8 + 8])
    if under == 0xFF:
        ao, bo, do = bg[6144 + c], bg_bytes, bgdom[c]
    else:
        ao = ramp[under * 4]
        bo = list(pat[ramp[under * 4 + 1] * 8:ramp[under * 4 + 1] * 8 + 8])
        do = ramp[under * 4 + 2]
    S = norm_col(dom)
    io = norm_col((ao & 7) | (ao & 0x40))
    po = norm_col(((ao >> 3) & 7) | (ao & 0x40))
    ms = mask_rows(mask)
    if S == io:
        return ao, [b | m for b, m in zip(bo, ms)]
    if S == po:
        return ao, [b & ~m & 255 for b, m in zip(bo, ms)]
    bright = (do & 0x40) if (S & 7) == 0 else (S & 0x40)
    return bright | ((do & 7) << 3) | (S & 7), ms


def screen(ph, bg, pat, ramp, bgdom):
    scr = bytearray(6912)
    for c, st in enumerate(cell_states(ph)):
        a, bs = compose_cell(st, c, bg, pat, ramp, bgdom)
        cx, cy = c & 31, c >> 5
        base = ((cy & 0x18) << 8) | ((cy & 7) << 5) | cx
        scr[6144 + c] = a
        for r in range(8):
            scr[base + r * 256] = bs[r]
    return bytes(scr)
