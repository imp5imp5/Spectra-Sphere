# model.py - exact integer model of the anti-aliased ray tracer (v6:
# 16-bit disc walk, see walk_params).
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

# root table: SQT[h] ~ 16*sqrt(h + 0.5), SQT[128 + h] ~ 16*sqrt(2h + 1):
# sqrt(c * 2^k) ~ SQT[128*(k&1) + (c >> 8)] << (k >> 1), see fsqrt16
SQT = [round(16 * math.sqrt(h + 0.5)) for h in range(128)] + \
      [min(255, round(16 * math.sqrt(2 * h + 1))) for h in range(128)]
assert max(SQT) <= 255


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


# ---- 16-bit walk (v6) ----
# The Z80 walks disc in 16 bits: c = disc / 2^k, k = 5..7 per sphere and
# phase (the smallest that keeps every walked |disc|, |dX| below 30000).
# Row starts are exact: the row recursion runs in 32 bits on values scaled
# by 2^(8-k), and the 16-bit c, d of a row are their bytes 1..2 (floor).
# Along a row: c += d, d += x with x = round(ddX / 2^k); d's start carries
# a correction that centres x's rounding error on the row.  REFINE walks
# its 16 fine rays in the same units (disc2 / 2^(k+2)).  Every value the
# Z80 holds in 16 bits is asserted to fit, so the Z80 never wraps.

def _s16(v):
    assert -32768 <= v < 32768, v
    return v


def walk_params(ph, si):
    key = (ph, si)
    if key not in _WP:
        _WP[key] = _walk_params(ph, si)
    return _WP[key]


_WP = {}


def _walk_params(ph, si):
    sp = sphere(ph, si)
    bb = bbox(sp)
    if bb is None:
        return None
    xlo, xhi, ylo, yhi = bb
    mx = 0
    for i in range(2 * ylo, 2 * yhi + 2):
        for j in range(2 * xlo, 2 * xhi + 3):
            d = disc_of(sp, j, i)
            mx = max(mx, abs(d), abs(disc_of(sp, j + 1, i) - d))
    k = 0
    while mx >> k >= 30000:
        k += 1
    assert 5 <= k <= 7, k
    S = 1 << (8 - k)
    ddX = 8 * sp['Lx'] ** 2 - 8 * sp['Q']
    ddY = 8 * sp['Ly'] ** 2 - 8 * sp['Q']
    dXY = -8 * sp['Lx'] * sp['Ly']
    x = (ddX * S + 128) >> 8                      # round(ddX / 2^k)
    N = 2 * (xhi - xlo + 1)
    comp = round((x * 256 - ddX * S) * (N - 1) / 2)
    j0, i0 = 2 * xlo, 2 * ylo
    D = disc_of(sp, j0, i0)
    return dict(sp=sp, bb=bb, k=k, x=_s16(x), Q=sp['Q'],
                DISC=D * S + 128,
                DX=(disc_of(sp, j0 + 1, i0) - D) * S + 128 - comp,
                DY=(disc_of(sp, j0, i0 + 1) - D) * S,
                DDY=ddY * S, DXY=dXY * S, ddX=ddX)


# ---- shading by a normal map (v7) ----
# The normal's x, y of a sphere's hit points are close to an affine function
# of the cell position; gen.py fits it per phase and sphere (least squares
# over the exact normals of the hit rays): u, v = (n + 1) * 16 * 256, so
# the high bytes index a 32x32 map of shades (NMAP).  The Z80 evaluates
# u = U0 + UX*(cx-xlo) + UY*(cy-ylo) (v alike) by additions only.

def _nmap_entry(iu, iv):
    u, v = (iu + 0.5) / 16 - 1, (iv + 0.5) / 16 - 1
    w = 1 - u * u - v * v
    if w < 0:
        n = math.sqrt(u * u + v * v)
        u, v, w = u / n, v / n, 0.0
    nz = -math.sqrt(w)
    lu = math.sqrt(LDX * LDX + LDY * LDY + LDZ * LDZ)
    sh = 30 * (u * LDX + v * LDY + nz * LDZ) / lu
    return max(-32, min(31, math.floor(sh + 0.5))) + 32


NMAP = [_nmap_entry(iu, iv) for iv in range(32) for iu in range(32)]
_SP = {}


def shade_params(ph, si):
    """(U0, UX, UY, V0, VX, VY) of sphere si at phase ph, or None."""
    key = (ph, si)
    if key not in _SP:
        _SP[key] = _shade_params(ph, si)
    return _SP[key]


def _shade_params(ph, si):
    sp = sphere(ph, si)
    bb = bbox(sp)
    if bb is None:
        return None
    xlo, xhi, ylo, yhi = bb
    Lv = (sp['Lx'], sp['Ly'], sp['Lz'])
    pts = []
    for i in range(2 * ylo, 2 * yhi + 2):
        for j in range(2 * xlo, 2 * xhi + 2):
            disc = disc_of(sp, j, i)
            if disc < 0:
                continue
            dx, dy = sample_ray(j, i)
            D = (dx, dy, DZ)
            K = dx * dx + dy * dy + DZ * DZ
            t = (-s_of(sp, j, i) - math.sqrt(disc)) / K
            n = [(Lv[q] + t * D[q]) / sp['r'] for q in range(3)]
            pts.append(((dx + 63) / 4 - xlo, (47 - dy) / 4 - ylo, n[0], n[1]))
    # least squares a + b*x + c*y; a tiny ridge keeps tiny spheres solvable
    A = [[0.0] * 3 for _ in range(3)]
    bu, bv = [0.0] * 3, [0.0] * 3
    for x, y, nx, ny in pts:
        r = (1.0, x, y)
        for p in range(3):
            for q in range(3):
                A[p][q] += r[p] * r[q]
            bu[p] += r[p] * nx
            bv[p] += r[p] * ny
    for p in range(3):
        A[p][p] += 1e-6 * len(pts)
    out = []
    for rhs in (bu, bv):
        M3 = [A[p][:] + [rhs[p]] for p in range(3)]
        for p in range(3):
            piv = max(range(p, 3), key=lambda q: abs(M3[q][p]))
            M3[p], M3[piv] = M3[piv], M3[p]
            for q in range(3):
                if q != p:
                    f = M3[q][p] / M3[p][p]
                    M3[q] = [M3[q][e] - f * M3[p][e] for e in range(4)]
        a0, b0, c0 = (M3[p][3] / M3[p][p] for p in range(3))
        out += [round((a0 + 1) * 4096), round(b0 * 4096), round(c0 * 4096)]
    assert all(-32768 <= x < 32768 for x in out), out
    return tuple(out)


def shade_nm(P, bb, base, cx, cy):
    U0, UX, UY, V0, VX, VY = P
    xlo, ylo = bb[0], bb[2]
    idx = []
    for w in (U0 + UX * (cx - xlo) + UY * (cy - ylo),
              V0 + VX * (cx - xlo) + VY * (cy - ylo)):
        assert -32768 <= w < 32768, w
        idx.append(max(0, min(31, w >> 8)))
    return base + NMAP[idx[1] * 32 + idx[0]]


def refine16(c, d, s, Ly, k, r0, r1, K):
    """Fine mask of an edge cell from the 16-bit walk state at its BR ray."""
    c1, fx, fy, fxy = K
    st = _s16(s >> (k - 5)) if Ly else 0          # (32*s) >> k
    F = _s16(c + (_s16(_s16(d + r0) - st) >> 2))
    qs = _s16(_s16(2 * st) + r1) >> 2
    p3 = _s16(c1 - _s16(2 * d)) >> 2
    RF, PF = [0] * 4, [0] * 4
    RF[3], PF[3] = F, p3
    for q in (2, 1, 0):
        RF[q] = _s16(RF[q + 1] + qs)
        qs = _s16(qs + fy)
        PF[q] = _s16(PF[q + 1] + fxy)
    mask = 0
    for q in (3, 2, 1, 0):
        f, dp = RF[q], PF[q]
        for p in (3, 2, 1, 0):
            if f >= 0:
                mask |= 1 << (q * 4 + p)
            if p:
                f = _s16(f + dp)
                dp = _s16(dp + fx)
    return mask


def trace(ph):
    """Per sphere: coarse masks[768] (bit TL=1 TR=2 BL=4 BR=8), shade ids
    and 16-bit fine masks (0xFFFF for full cells, refined for edge cells),
    exactly as the Z80's 16-bit walk computes them."""
    out = []
    for si in range(2):
        m = [0] * 768
        sh = [0] * 768
        fm = [0] * 768
        P = walk_params(ph, si)
        if P:
            sp, k = P['sp'], P['k']
            SP = shade_params(ph, si)
            xlo, xhi, ylo, yhi = P['bb']
            x, y, z = P['x'], _s16(P['DDY'] >> 8), _s16(P['DXY'] >> 8)
            c2 = _s16(-(z >> 1))
            c1 = _s16(x + c2)
            c0 = _s16(_s16(_s16(y + 2 * z) - 3 * x) >> 3)
            K = (c1, x >> 2, y >> 2, z >> 2)
            Ly = sp['Ly']
            sX, sY = 2 * sp['Lx'], -2 * Ly
            DISC, DX, DY = P['DISC'], P['DX'], P['DY']
            s0 = s_of(sp, 2 * xlo, 2 * ylo)
            for i in range(2 * ylo, 2 * yhi + 2):
                cy, bottom = i >> 1, i & 1
                c, d = _s16(DISC >> 8), _s16(DX >> 8)
                if bottom:
                    q4 = _s16((4 * P['Q'] * (46 - 4 * cy)) >> k)
                    r0 = _s16(c0 + q4)
                    r1 = _s16(_s16(c2 - q4) - q4)
                for n in range(2 * (xhi - xlo + 1)):
                    j = 2 * xlo + n
                    cc = cy * 32 + (j >> 1)
                    s = s0 + sX * n
                    _s16(c)
                    if c >= 0:
                        if m[cc] == 0:
                            sh[cc] = shade_nm(SP, P['bb'], sp['base'], j >> 1, cy)
                        m[cc] |= (1 << (j & 1)) << (2 * bottom)
                    if bottom and (j & 1) and 1 <= m[cc] <= 14:
                        fm[cc] = refine16(c, d, s, Ly, k, r0, r1, K)
                    c += d                # 16-bit sums wrap harmlessly;
                    d += x                # values are checked where used
                if not bottom:
                    # every other cell inside the top-row run: mean shade
                    xs = [u for u in range(32) if m[cy * 32 + u]]
                    if xs:
                        for u in range(xs[0] + 2, xs[-1] - 1):
                            if u & 1:
                                cc = cy * 32 + u
                                sh[cc] = (sh[cc - 1] + sh[cc + 1] + 1) >> 1
                DISC += DY
                DY += P['DDY']
                DX += P['DXY']
                s0 += sY
        for cc in range(768):
            if m[cc] == 15:
                fm[cc] = 0xFFFF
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


# ---- screen after a sequence of frames (only changed cells are drawn) ----
class Display:
    """The screen after a sequence of frames, as the Z80 draws it."""

    def __init__(self, bg, pat, ramp, bgdom):
        self.t = (bg, pat, ramp, bgdom)
        self.scr = bytearray(bg[:6912])
        self.state = [(0xFF, 0, 0xFF)] * 768

    def frame(self, ph):
        for c, st in enumerate(cell_states(ph)):
            if st == self.state[c]:
                continue
            self.state[c] = st
            a, bs = compose_cell(st, c, *self.t)
            cx, cy = c & 31, c >> 5
            base = ((cy & 0x18) << 8) | ((cy & 7) << 5) | cx
            self.scr[6144 + c] = a
            for r in range(8):
                self.scr[base + r * 256] = bs[r]
        return bytes(self.scr)
