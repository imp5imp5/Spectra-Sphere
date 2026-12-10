# run.py - headless run of the demo in the kosarev/zx emulator.
#   python run.py [seconds]   -> frame.png (screen as the emulator shows it)
import sys
import numpy as np
import zx
from PIL import Image

ADDR, PC, NMTAB, BGSCR = 0x5B00, 0x9340, 0xCC00, 0xE400


def load_run(binpath='raydemo.bin', bgpath='bg.bin', run_s=3.0,
             nmpath='nmtab.bin'):
    s = zx.Spectrum(headless=True)
    s.write(ADDR, open(binpath, 'rb').read())
    # zx writes above 0xC000 only page-aligned
    hi = bytearray(BGSCR - 0xC000)
    nm = open(nmpath, 'rb').read()
    hi[NMTAB - 0xC000:NMTAB - 0xC000 + len(nm)] = nm
    s.write(0xC000, bytes(hi) + open(bgpath, 'rb').read(), ram_page=0)
    s.pc = PC
    s.run(duration=run_s)
    return s


def save_frame_png(s, path='frame.png', scale=2):
    # the core's pixels are 0x00RRGGBB words: bytes B, G, R, 0 in memory
    arr = np.frombuffer(s.get_frame_pixels(), dtype=np.uint8).reshape(280, 352, 4)
    rgb = arr[:, :, [2, 1, 0]]
    Image.fromarray(rgb).resize((352 * scale, 280 * scale), Image.NEAREST).save(path)


if __name__ == '__main__':
    secs = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    s = load_run(run_s=secs)
    save_frame_png(s)
    print(f'wrote frame.png after {secs} s; theta={s.read(0x5E20, 1)[0]}')
