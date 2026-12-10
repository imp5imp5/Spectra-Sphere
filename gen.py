# gen.py - geometry/math tables for raytrace.z80 (v3, anti-aliased).
# Graphics tables (background, patterns, ramps) come from gen_dither.py.
#
#   gtab.bin     768   G per cell = round(64 * D.Lt / K), s8
#   sqt.bin      256   fsqrt table, see model.fsqrt
#   multab.bin   1024  quarter squares n*n//4, n=0..511: lo bytes (2 pages),
#                      then hi bytes (2 pages)
#   exptab.bin   16    fine-mask nibble -> pixel byte (2 pixels per bit)
#   phtab.bin    10240 per orbit phase (128) and sphere (2), 40 bytes:
#      +0 xlo +1 xhi +2 ylo +3 yhi   cell box of the sphere (xlo=255: none)
#      +4  s0    s16  s at the box's first sample (j0=2*xlo, i0=2*ylo)
#      +6  disc0 s32  disc there
#      +10 dX    s32  disc(j0+1,i0) - disc(j0,i0)
#      +14 dY    s32  disc(j0,i0+1) - disc(j0,i0)
#      +18 ddX   s32  second difference along a row (constant)
#      +22 ddY   s32  second difference down a column (constant)
#      +26 dXY   s32  change of dX from one sample row to the next
#      +30 sX    s16  s step per sample along a row (2*Lx)
#      +32 sY    s16  s step per sample row (-2*Ly)
#      +34 LLt   s16  L . light
#      +36 M  +37 ramp base  +38 index of the nearer sphere  +39 0
import struct
import model as m

open('gtab.bin', 'wb').write(bytes(g & 255 for g in m.GTAB))
open('sqt.bin', 'wb').write(bytes(m.SQT))

q = [n * n // 4 for n in range(512)]
open('multab.bin', 'wb').write(bytes(v & 255 for v in q) + bytes(v >> 8 for v in q))

open('exptab.bin', 'wb').write(bytes(m.EXP))

REC = 40
ph = bytearray()
for p in range(m.NPH):
    near = m.near_sphere(p)
    for si in range(2):
        sp = m.sphere(p, si)
        bb = m.bbox(sp)
        if bb is None:
            ph += bytes([255] * 4) + bytes(REC - 4)
            continue
        xlo, xhi, ylo, yhi = bb
        j0, i0 = 2 * xlo, 2 * ylo
        d = lambda j, i: m.disc_of(sp, j, i)
        dX = d(j0 + 1, i0) - d(j0, i0)
        dY = d(j0, i0 + 1) - d(j0, i0)
        ddX = 8 * sp['Lx'] ** 2 - 8 * sp['Q']
        ddY = 8 * sp['Ly'] ** 2 - 8 * sp['Q']
        dXY = -8 * sp['Lx'] * sp['Ly']
        # the Z80 relies on: disc concave along a row (the hits of a sample
        # row are one run) and Ly = 8 or 0 (REFINE's s terms are shifts)
        assert ddX < 0 and sp['Ly'] in (0, 8)
        # the finite differences must reproduce disc exactly
        assert d(j0 + 2, i0) - 2 * d(j0 + 1, i0) + d(j0, i0) == ddX
        assert d(j0, i0 + 2) - 2 * d(j0, i0 + 1) + d(j0, i0) == ddY
        assert (d(j0 + 1, i0 + 1) - d(j0, i0 + 1)) - dX == dXY
        sX, sY = 2 * sp['Lx'], -2 * sp['Ly']
        assert m.s_of(sp, j0 + 1, i0 + 1) == m.s_of(sp, j0, i0) + sX + sY
        rec = struct.pack('<4BhiiiiiihhhBBBB', xlo, xhi, ylo, yhi,
                          m.s_of(sp, j0, i0), d(j0, i0), dX, dY, ddX, ddY, dXY,
                          sX, sY, sp['LLt'], sp['M'], sp['base'], near, 0)
        assert len(rec) == REC
        ph += rec
assert len(ph) == m.NPH * 2 * REC
open('phtab.bin', 'wb').write(ph)
print('gen.py: gtab, sqt, multab, exptab, phtab written')
