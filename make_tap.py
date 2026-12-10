# make_tap.py - packs the demo into a loadable ZX Spectrum 48K tape image.
#
#   python make_tap.py              -> raydemo.tap
#   python make_tap.py -o other.tap
#
#   10 BORDER 0: CLEAR 35839: LOAD ""CODE : LOAD ""CODE : RANDOMIZE USR stub
#
# Block 1: [raydemo.bin + nmtab.bin + stub] at 0x8C00.  raydemo.bin lives at
# 0x5B00.., over the BASIC system variables, so it cannot be LOADed in place:
# the stub (DI first) copies it down to 0x5B00, then nmtab.bin (normal map
# and shading fits) up to 0xCC00, and jumps to the entry 0x9340; the demo
# initialises its own buffers and never returns.  Both copies go to lower
# addresses than their sources, and the stub sits above every destination.
# Block 2: bg.bin (background screen, 6912 bytes) straight to 0xE400.
import argparse, struct

BIN_ADDR, ENTRY = 0x5B00, 0x9340     # 'start' in raytrace.z80
LOAD_ADDR = 0x8C00
BG_ADDR = 0xE400            # BGSCR in raytrace.z80
NM_ADDR = 0xCC00            # NMAP in raytrace.z80


def tap_block(flag, data):
    body = bytes([flag]) + data
    x = 0
    for b in body:
        x ^= b
    return struct.pack('<H', len(body) + 1) + body + bytes([x])


def header(kind, name, length, p1, p2):
    nm = name.encode('ascii')[:10].ljust(10)
    return tap_block(0x00, bytes([kind]) + nm + struct.pack('<HHH', length, p1, p2))


def num(n):
    # BASIC literal: ASCII digits + hidden 5-byte small-integer form
    return str(n).encode() + b'\x0e\x00\x00' + struct.pack('<H', n) + b'\x00'


def basic_line(no, body):
    body += b'\x0d'
    return struct.pack('>H', no) + struct.pack('<H', len(body)) + body


def stub(img_len, nm_len):
    s = bytearray()
    s += b'\xf3'                                         # di
    s += b'\x21' + struct.pack('<H', LOAD_ADDR)          # ld hl, image
    s += b'\x11' + struct.pack('<H', BIN_ADDR)           # ld de, 0x5B00
    s += b'\x01' + struct.pack('<H', img_len)            # ld bc, len
    s += b'\xed\xb0'                                     # ldir
    s += b'\x11' + struct.pack('<H', NM_ADDR)            # ld de, 0xCC00 (hl: nmtab)
    s += b'\x01' + struct.pack('<H', nm_len)             # ld bc, len
    s += b'\xed\xb0'                                     # ldir
    s += b'\xc3' + struct.pack('<H', ENTRY)              # jp ENTRY
    return bytes(s)


def build(binpath, bgpath, nmpath='nmtab.bin'):
    img = open(binpath, 'rb').read()
    bg = open(bgpath, 'rb').read()
    nm = open(nmpath, 'rb').read()
    assert len(bg) == 6912
    code = img + nm + stub(len(img), len(nm))
    stub_addr = LOAD_ADDR + len(img) + len(nm)
    assert LOAD_ADDR + len(code) <= BG_ADDR, 'staged block would overlap bg'
    assert BIN_ADDR + len(img) <= stub_addr, 'image copy would hit the stub'
    assert NM_ADDR <= LOAD_ADDR + len(img), 'nmtab copy must go downwards'
    assert NM_ADDR + len(nm) <= stub_addr, 'nmtab copy would hit the stub'

    T = {'BORDER': 0xE7, 'CLEAR': 0xFD, 'LOAD': 0xEF, 'CODE': 0xAF,
         'RANDOMIZE': 0xF9, 'USR': 0xC0}
    line = (bytes([T['BORDER']]) + num(0) + b':' +
            bytes([T['CLEAR']]) + num(LOAD_ADDR - 1) + b':' +
            bytes([T['LOAD']]) + b'""' + bytes([T['CODE']]) + b':' +
            bytes([T['LOAD']]) + b'""' + bytes([T['CODE']]) + b':' +
            bytes([T['RANDOMIZE'], T['USR']]) + num(stub_addr))
    prog = basic_line(10, line)

    tap = header(0, 'raydemo', len(prog), 10, len(prog)) + tap_block(0xFF, prog)
    tap += header(3, 'raydemoC', len(code), LOAD_ADDR, 0x8000) + tap_block(0xFF, code)
    tap += header(3, 'raydemoBG', len(bg), BG_ADDR, 0x8000) + tap_block(0xFF, bg)
    return tap, code


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--bin', default='raydemo.bin')
    ap.add_argument('-o', '--out', default='raydemo.tap')
    ap.add_argument('--bg', default='bg.bin')
    a = ap.parse_args()
    tap, code = build(a.bin, a.bg)
    open(a.out, 'wb').write(tap)
    print(f'wrote {a.out}: {len(tap)} bytes, code block {len(code)} bytes '
          f'at {LOAD_ADDR:#06x}, background at {BG_ADDR:#06x}')
