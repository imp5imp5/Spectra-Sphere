# make_tap.py - packs the demo into a loadable ZX Spectrum 48K tape image.
#
#   python make_tap.py              -> raydemo.tap
#   python make_tap.py -o other.tap
#
#   10 BORDER 0: CLEAR 40959: LOAD ""CODE : LOAD ""CODE : RANDOMIZE USR 40960
#
# Block 1: [stub + raydemo.bin] at 0xA000.  raydemo.bin lives at 0x5B00..,
# over the BASIC system variables, so it cannot be LOADed in place: the stub
# (DI first) copies it down to 0x5B00 and jumps to the entry 0x9340; the
# demo initialises its own buffers and never returns.
# Block 2: bg.bin (background screen, 6912 bytes) straight to 0xE400.
import argparse, struct

BIN_ADDR, ENTRY = 0x5B00, 0x9340     # 'start' in raytrace.z80
LOAD_ADDR = 0xA000
BG_ADDR = 0xE400            # BGSCR in raytrace.z80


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


def stub(payload_len):
    s = bytearray()
    s += b'\xf3'                                         # di
    s += b'\x21' + struct.pack('<H', 0)                  # ld hl, payload (patched)
    s += b'\x11' + struct.pack('<H', BIN_ADDR)           # ld de, 0x5B00
    s += b'\x01' + struct.pack('<H', payload_len)        # ld bc, len
    s += b'\xed\xb0'                                     # ldir
    s += b'\xc3' + struct.pack('<H', ENTRY)              # jp ENTRY
    s[2:4] = struct.pack('<H', LOAD_ADDR + len(s))
    return bytes(s)


def build(binpath, bgpath):
    img = open(binpath, 'rb').read()
    bg = open(bgpath, 'rb').read()
    assert len(bg) == 6912
    assert BIN_ADDR + len(img) <= LOAD_ADDR, 'image would overlap the loader'
    code = stub(len(img)) + img
    assert LOAD_ADDR + len(code) <= BG_ADDR, 'staged image would overlap bg'

    T = {'BORDER': 0xE7, 'CLEAR': 0xFD, 'LOAD': 0xEF, 'CODE': 0xAF,
         'RANDOMIZE': 0xF9, 'USR': 0xC0}
    line = (bytes([T['BORDER']]) + num(0) + b':' +
            bytes([T['CLEAR']]) + num(LOAD_ADDR - 1) + b':' +
            bytes([T['LOAD']]) + b'""' + bytes([T['CODE']]) + b':' +
            bytes([T['LOAD']]) + b'""' + bytes([T['CODE']]) + b':' +
            bytes([T['RANDOMIZE'], T['USR']]) + num(LOAD_ADDR))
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
