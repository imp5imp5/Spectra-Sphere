# gen.py - geometry/math tables for raytrace.z80 (v3, anti-aliased).
# Graphics tables (background, patterns, ramps) come from gen_dither.py.
#
#   gtab.bin     768   -G per cell, G = round(64 * D.Lt / K) (< 0 where hit)
#   sqt.bin      256   fsqrt table, see model.fsqrt
#   multab.bin   1024  quarter squares n*n//4, n=0..511: lo bytes (2 pages),
#                      then hi bytes (2 pages)
#   exptab.bin   16    fine-mask nibble -> pixel byte (2 pixels per bit)
#   phtab.bin    10240 per orbit phase (128) and sphere (2), 40 bytes:
#      +0 xlo +1 xhi +2 ylo +3 yhi   cell box of the sphere (xlo=255: none)
#      +4  s0    s16  s at the box's first sample (j0=2*xlo, i0=2*ylo)
#      the row values are scaled by 2^(8-k): their bytes 1..2 are the
#      16-bit walk values (disc / 2^k), see model.walk_params
#      +6  disc0 s32  disc there (+128: rounding)
#      +10 dX    s32  disc(j0+1,i0) - disc(j0,i0) (+ rounding, correction)
#      +14 dY    s32  disc(j0,i0+1) - disc(j0,i0)
#      +18 x     s16  round(ddX / 2^k): 16-bit second difference along a row
#      +20 Q     u16  |L|^2 - r^2
#      +22 ddY   s32  second difference down a column (constant)
#      +26 dXY   s32  change of dX from one sample row to the next
#      +30 sX    s16  s step per sample along a row (2*Lx)
#      +32 sY    s16  s step per sample row (-2*Ly)
#      +34 LLt   s16  L . light
#      +36 M  +37 ramp base  +38 index of the nearer sphere  +39 k
import struct
import model as m

open('gtab.bin', 'wb').write(bytes(-g & 255 for g in m.GTAB))   # -G: G < 0 where hit
open('sqt.bin', 'wb').write(bytes(m.SQT))

q = [n * n // 4 for n in range(512)]
open('multab.bin', 'wb').write(bytes(v & 255 for v in q) + bytes(v >> 8 for v in q))

open('exptab.bin', 'wb').write(bytes(m.EXP))

REC = 40
ph = bytearray()
for p in range(m.NPH):
    near = m.near_sphere(p)
    m.trace(p)                  # runs the model's 16-bit range checks
    for si in range(2):
        P = m.walk_params(p, si)
        if P is None:
            ph += bytes([255] * 4) + bytes(REC - 4)
            continue
        sp = P['sp']
        xlo, xhi, ylo, yhi = P['bb']
        j0, i0 = 2 * xlo, 2 * ylo
        # the Z80 relies on: disc concave along a row (the hits of a sample
        # row are one run) and Ly = 8 or 0 (REFINE's s term is a shift)
        assert P['ddX'] < 0 and P['x'] < 0 and sp['Ly'] in (0, 8)
        sX, sY = 2 * sp['Lx'], -2 * sp['Ly']
        assert m.s_of(sp, j0 + 1, i0 + 1) == m.s_of(sp, j0, i0) + sX + sY
        rec = struct.pack('<4BhiiihHiihhhBBBB', xlo, xhi, ylo, yhi,
                          m.s_of(sp, j0, i0), P['DISC'], P['DX'], P['DY'],
                          P['x'], P['Q'], P['DDY'], P['DXY'],
                          sX, sY, sp['LLt'], sp['M'], sp['base'], near, P['k'])
        assert len(rec) == REC
        ph += rec
assert len(ph) == m.NPH * 2 * REC

# nmtab.bin (4096, tape block at 0xCC00): NMAP 32x32 shades 0..63, then per
# phase and sphere (U0, UX, UY, V0, VX, VY) s16, see model.shade_params
nm = bytearray(m.NMAP)
for p in range(m.NPH):
    for si in range(2):
        P = m.shade_params(p, si)
        nm += struct.pack('<6h', *(P or (0,) * 6))
assert len(nm) == 4096
open('nmtab.bin', 'wb').write(nm)
open('phtab.bin', 'wb').write(ph)
print('gen.py: gtab, sqt, multab, exptab, phtab, nmtab written')
