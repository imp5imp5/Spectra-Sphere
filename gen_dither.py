# gen_dither.py - pixel-resolution graphics for the ray tracer.
#
# The ZX screen has one ink + one paper colour per 8x8 cell.  Intermediate
# colours are emulated with an ordered 8x8 Bayer dither between the two.
#
# Outputs:
#   bg.bin       6912 bytes  static background (sky, sun, haze, checkerboard
#                            plane) as a ready Spectrum screen: 6144 pixel
#                            bytes in screen layout + 768 attributes.
#                            Loaded at BGSCR (0xE400); the demo copies it to
#                            0x4000 and restores cells from it.
#   pattab.bin   65*8 bytes  dither pattern for ink coverage level 0..64
#   ramptab.bin  128*4 bytes per sphere 64 shades: (attribute, level,
#                            dominant colour, 0)
#   bgdom.bin    768 bytes   dominant colour of each background cell
#   bg_preview.png           preview of bg.bin as the emulator shows it
#
# Colours are mixed in linear light: a 50% dither of 0 and 204 looks like
# ~150, not 102.
import math
import numpy as np
from PIL import Image

W, H = 256, 192
LEVEL = (204, 255)              # emulator: normal / bright channel value

# ---- 8x8 Bayer matrix, values 0..63 ----
def bayer(n):
    if n == 1:
        return np.zeros((1, 1), dtype=int)
    b = bayer(n // 2)
    return np.block([[4 * b, 4 * b + 2], [4 * b + 3, 4 * b + 1]])
BAYER = bayer(8)


def srgb_to_lin(c):
    c = np.asarray(c, dtype=float) / 255.0
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def lin_to_srgb(c):
    c = np.clip(c, 0, 1)
    return np.where(c <= 0.0031308, c * 12.92, 1.055 * c ** (1 / 2.4) - 0.055) * 255


def zx_rgb(ink, bright):
    lv = LEVEL[bright]
    return ((lv if ink & 2 else 0), (lv if ink & 4 else 0), (lv if ink & 1 else 0))


# candidate (paper, ink, bright) pairs, linear colours
PAIRS = []
for br in (0, 1):
    for p in range(8):
        for i in range(p, 8):
            if br == 1 and p == 0 and i == 0:
                continue        # black is the same in both
            PAIRS.append((p, i, br))
PAIR_P = np.array([srgb_to_lin(zx_rgb(p, b)) for p, i, b in PAIRS])
PAIR_I = np.array([srgb_to_lin(zx_rgb(i, b)) for p, i, b in PAIRS])
WEIGHT = np.array([0.30, 0.59, 0.11])       # error weight (R,G,B)


def fit_cell(target):
    """target: (N,3) linear colours.  Returns (paper, ink, bright, f[N])
    with f = ink coverage 0..1 per pixel, minimising the weighted error of
    the per-pixel mix (in a perceptual-ish sqrt space)."""
    P = PAIR_P[:, None, :]                  # (K,1,3)
    D = (PAIR_I - PAIR_P)[:, None, :]
    T = target[None, :, :]                  # (1,N,3)
    dd = np.sum(D * D * WEIGHT, axis=2)     # (K,1)
    f = np.where(dd > 0, np.sum((T - P) * D * WEIGHT, axis=2) / np.maximum(dd, 1e-12), 0)
    f = np.clip(f, 0, 1)
    rec = P + f[:, :, None] * D
    err = np.sum(WEIGHT * (np.sqrt(T) - np.sqrt(rec)) ** 2, axis=(1, 2))
    k = int(np.argmin(err))
    p, i, b = PAIRS[k]
    return p, i, b, f[k]


def attr_byte(paper, ink, bright):
    return (bright << 6) | (paper << 3) | ink


# ---------------------------------------------------------------- the scene
# Camera as in the Z80 code: ray (dx, dy, 64) in 4.4 units, camera at y=2
# (32/16), plane y=0.  Cell (cx,cy) ray dx=4cx-63, dy=47-4cy at the cell
# centre, so at screen position (x, y): dx = x/2 - 65, dy = 49 - y/2.
def hexc(s):
    return srgb_to_lin([int(s[i:i + 2], 16) for i in (1, 3, 5)])

# Spectrum-friendly palette: every gradient runs between two ZX colours of
# the same brightness, so each cell needs exactly one ink/paper pair.
ZXN = [srgb_to_lin(zx_rgb(i, 0)) for i in range(8)]     # normal
ZXB = [srgb_to_lin(zx_rgb(i, 1)) for i in range(8)]     # bright
BLACK, BLUE, RED, MAGENTA, GREEN, CYAN, YELLOW, WHITE = range(8)
SKY = [(0.00, ZXB[WHITE] * 0.55 + ZXB[MAGENTA] * 0.45),  # horizon glow
       (0.05, ZXB[MAGENTA]),
       (0.13, ZXN[MAGENTA]),
       (0.30, ZXN[MAGENTA] * 0.25 + ZXN[BLUE] * 0.75),
       (0.45, ZXN[BLUE] * 0.6),
       (0.65, ZXN[BLACK])]
SUN_TOP, SUN_BOT = ZXN[YELLOW], ZXN[RED]
TILE_A, TILE_B = ZXN[BLUE], ZXN[CYAN]
FAR = (ZXN[BLUE] + ZXN[CYAN]) / 2
SUN = np.array([-20.0, 26.0, 64.0])
SUN /= np.linalg.norm(SUN)
SUN_R = math.radians(9.0)
TILE = 1.0                      # tile size, world units (sphere r = 1.25)


def ramp(stops, x):
    x = np.clip(x, stops[0][0], stops[-1][0])
    out = np.zeros(x.shape + (3,))
    for (x0, c0), (x1, c1) in zip(stops, stops[1:]):
        m = (x >= x0) & (x <= x1)
        t = ((x - x0) / (x1 - x0))[m][:, None]
        out[m] = c0 * (1 - t) + c1 * t
    return out


def scene(dx, dy):
    """dx, dy: arrays of ray components (dz=64).  Returns linear RGB."""
    n = np.sqrt(dx * dx + dy * dy + 64 * 64)
    ux, uy, uz = dx / n, dy / n, 64 / n
    out = np.zeros(dx.shape + (3,))

    sky = uy >= 0
    # sky gradient + haze
    col = ramp(SKY, dy / 64.0)     # rows stay uniform -> one pair per row
    # sun: disc with synthwave stripes
    ang = np.arccos(np.clip(ux * SUN[0] + uy * SUN[1] + uz * SUN[2], -1, 1))
    # position inside the sun disc: v = -1 (top) .. +1 (bottom)
    up = np.array([0.0, 1.0, 0.0]) - SUN[1] * SUN
    up /= np.linalg.norm(up)
    v = -(ux * up[0] + uy * up[1] + uz * up[2]) / math.sin(SUN_R)
    stripe = np.zeros_like(v, dtype=bool)          # stripes clash: 3 colours per cell
    disc = (ang < SUN_R) & ~stripe
    tv = np.clip((v + 1) / 2, 0, 1)[..., None]
    sun_col = SUN_TOP * (1 - tv) + SUN_BOT * tv
    col = np.where(disc[..., None], sun_col, col)
    out[sky] = col[sky]

    # plane y=0 seen from height 2
    pl = ~sky
    s = 2.0 / np.maximum(-uy[pl], 1e-6)
    X, Z = s * ux[pl], s * uz[pl]
    chk = (np.floor(X / TILE).astype(int) ^ np.floor(Z / TILE).astype(int)) & 1
    pc = np.where(chk[:, None] == 0, TILE_A, TILE_B)
    # far away the tiles are sub-pixel: fade to their average (no moire)
    fog = np.clip((Z - 25.0) / 40.0, 0, 1)[:, None]
    pc = pc * (1 - fog) + FAR * fog
    out[pl] = pc
    return out


def render_target(ss=4):
    """Supersampled linear image (H, W, 3)."""
    o = (np.arange(ss) + 0.5) / ss - 0.5
    ox, oy = np.meshgrid(o, o)
    px, py = np.meshgrid(np.arange(W) + 0.5, np.arange(H) + 0.5)
    acc = np.zeros((H, W, 3))
    for sx, sy in zip(ox.ravel(), oy.ravel()):
        x = px + sx
        y = py + sy
        acc += scene(x / 2 - 65.0, 49.0 - y / 2)
    return acc / (ss * ss)


def screen_addr(x_byte, y):
    return ((y & 0xC0) << 5) | ((y & 7) << 8) | ((y & 0x38) << 2) | x_byte


def make_bg(target):
    pix = bytearray(6144)
    attrs = bytearray(768)
    for cy in range(24):
        for cx in range(32):
            blk = target[cy * 8:cy * 8 + 8, cx * 8:cx * 8 + 8].reshape(64, 3)
            p, i, b, f = fit_cell(blk)
            lv = np.round(f.reshape(8, 8) * 64)
            on = BAYER < lv                      # ink where bayer < level
            attrs[cy * 32 + cx] = attr_byte(p, i, b)
            for r in range(8):
                byte = 0
                for c in range(8):
                    byte = (byte << 1) | int(on[r, c])
                pix[screen_addr(cx, cy * 8 + r)] = byte
    return bytes(pix) + bytes(attrs)


def pattern(level):
    on = BAYER < level
    return bytes(int(''.join('1' if v else '0' for v in row), 2) for row in on)


# ---------------------------------------------------------------- spheres
# Shade index v (s8, clamped -32..31) ~ 30*cos(normal, light).  Entry
# v+32 of a sphere's 64-entry ramp holds (attribute, coverage level).
def mix(c0, c1, t):
    return c0 * (1 - t) + c1 * t

# Brightness I (0..1.1) -> colour, as chains of ZX colour mixes.
SPHERE_RAMPS = [
    [(0.00, ZXN[BLACK]),                         # sphere 0: chrome magenta
     (0.18, mix(ZXN[BLACK], ZXN[MAGENTA], 0.35)),
     (0.60, ZXN[MAGENTA]),
     (0.85, ZXB[MAGENTA]),
     (1.00, mix(ZXB[MAGENTA], ZXB[WHITE], 0.5)),
     (1.10, ZXB[WHITE])],
    [(0.00, ZXN[BLACK]),                         # sphere 1: chrome cyan
     (0.18, mix(ZXN[BLACK], ZXN[BLUE], 0.5)),
     (0.45, ZXN[BLUE]),
     (0.70, ZXN[CYAN]),
     (0.85, ZXB[CYAN]),
     (1.00, mix(ZXB[CYAN], ZXB[WHITE], 0.5)),
     (1.10, ZXB[WHITE])],
]


def sphere_colour(stops, v):
    c = max(-1.0, min(1.0, v / 30.0))           # cos(normal, light)
    if c < 0:
        i = 0.18 * (1 + c)                      # shadow side: fade to black
    else:
        i = 0.18 + 0.82 * c + 0.25 * c ** 16    # diffuse + highlight
    return ramp(stops, np.array([i]))[0]


def fit_flat(colour):
    """Best (attr, level) for a flat colour."""
    p, i, b, f = fit_cell(np.array([colour]))
    lvl = int(round(f[0] * 64))
    if lvl == 0:
        i = p                      # pure paper: keep ink=paper (cosmetic)
    return attr_byte(p, i, b), lvl


def dominant(attr, level):
    """The colour covering most of a cell: colour | bright << 6."""
    c = attr & 7 if level >= 32 else (attr >> 3) & 7
    return c | (attr & 0x40)


def make_ramps():
    """4 bytes per shade: attribute, coverage level, dominant colour, 0."""
    out = bytearray()
    for stops in SPHERE_RAMPS:
        for idx in range(64):
            a, l = fit_flat(sphere_colour(stops, idx - 32))
            out += bytes((a, l, dominant(a, l), 0))
    return bytes(out)


def make_bgdom(bg):
    """Dominant colour of every background cell."""
    out = bytearray()
    for c in range(768):
        cx, cy = c & 31, c >> 5
        base = ((cy & 0x18) << 8) | ((cy & 7) << 5) | cx
        ink = sum(bin(bg[base + r * 256]).count('1') for r in range(8))
        out.append(dominant(bg[6144 + c], ink))
    return bytes(out)


# ---------------------------------------------------------------- preview
def screen_to_rgb(scr):
    img = np.zeros((H, W, 3), dtype=np.uint8)
    for y in range(H):
        for xb in range(32):
            byte = scr[screen_addr(xb, y)]
            a = scr[6144 + (y // 8) * 32 + xb]
            ink, paper, br = a & 7, (a >> 3) & 7, (a >> 6) & 1
            for b in range(8):
                c = ink if byte & (0x80 >> b) else paper
                img[y, xb * 8 + b] = zx_rgb(c, br)
    return img


if __name__ == '__main__':
    target = render_target()
    Image.fromarray(lin_to_srgb(target).astype(np.uint8)).resize(
        (W * 2, H * 2), Image.NEAREST).save('bg_target.png')
    bg = make_bg(target)
    assert len(bg) == 6912
    open('bg.bin', 'wb').write(bg)
    Image.fromarray(screen_to_rgb(bg)).resize((W * 2, H * 2), Image.NEAREST).save('bg_preview.png')
    pat = b''.join(pattern(l) for l in range(65))
    open('pattab.bin', 'wb').write(pat)
    rt = make_ramps()
    assert len(rt) == 512
    open('ramptab.bin', 'wb').write(rt)
    open('bgdom.bin', 'wb').write(make_bgdom(bg))
    print('gen_dither.py: bg.bin, bgdom.bin, pattab.bin, ramptab.bin written')
