# verify.py - checks the whole Z80 screen (pixels + attributes) against the
# exact Python model (model.py), and measures the frame rate.
#
#   python verify.py           single frames at several phases, free runs of
#                              different lengths (test the dirty-cell
#                              updates, the last wraps THETA), frame rate
#   python verify.py 0 32 90   single frames at these THETA values
import sys
import zx
import model

ADDR, ENTRY, BGSCR = 0x5B00, 0x9340, 0xE400
THETA_A, STOPF_A = 0x5E20, 0x5E21

BIN = open('raydemo.bin', 'rb').read()
BG = open('bg.bin', 'rb').read()
PAT = open('pattab.bin', 'rb').read()
RAMP = open('ramptab.bin', 'rb').read()
BGDOM = open('bgdom.bin', 'rb').read()
NM = open('nmtab.bin', 'rb').read()
NMTAB = 0xCC00


def boot(theta=0, stop=False):
    s = zx.Spectrum(headless=True)
    s.write(ADDR, BIN)
    # zx writes above 0xC000 only page-aligned
    hi = bytearray(BGSCR - 0xC000)
    hi[NMTAB - 0xC000:NMTAB - 0xC000 + len(NM)] = NM
    s.write(0xC000, bytes(hi) + BG, ram_page=0)
    s.write(THETA_A, bytes([theta & 255]))
    s.write(STOPF_A, b'\x01' if stop else b'\x00')
    s.pc = ENTRY
    return s


def run_to_halt(s, step=0.2, limit=200):
    last = None
    for _ in range(limit):
        s.run(duration=step)
        if s.pc == last:
            return
        last = s.pc
    raise RuntimeError('demo did not halt')


def cell_of(addr):
    if addr >= 6144:
        return addr - 6144
    y = ((addr >> 5) & 0xC0) | ((addr >> 2) & 0x38) | ((addr >> 8) & 7)
    return (y // 8) * 32 + (addr & 31)


def compare(s, label, exp=None):
    theta = s.read(THETA_A, 1)[0]
    ph = (theta >> 1) & 127
    got = bytes(s.read(0x4000, 6912))
    if exp is None:                  # first frame: drawn over the background
        exp = model.screen(ph, BG, PAT, RAMP, BGDOM)
    bad = sorted({cell_of(a) for a in range(6912) if got[a] != exp[a]})
    st = model.cell_states(ph)
    full = sum(1 for t, m, u in st if m == 0xFFFF)
    edge = sum(1 for t, m, u in st if t != 0xFF and m != 0xFFFF)
    print(f'{label}: theta={theta:3d} full={full:3d} edge={edge:3d} '
          f'mismatched cells={len(bad)}')
    for c in bad[:8]:
        print(f'   cell ({c & 31},{c >> 5}) state={st[c]}')
    return len(bad)


def orbit_fps(patches=(), step=0.05):
    """Average frame rate over one full orbit (128 frames, 256 THETA)."""
    s = boot()
    for addr, data in patches:
        s.write(addr, bytes(data))
    s.run(duration=step)
    # time from the emulator's own frame counter: run() always completes
    # whole 1/50 s frames, so a step of 0.05 s really runs 0.06 s
    prev, done, f0 = s.read(THETA_A, 1)[0], 0, s.frame_count
    while done < 256:
        s.run(duration=step)
        cur = s.read(THETA_A, 1)[0]
        done += (cur - prev) & 255
        prev = cur
    return (done // 2) / ((s.frame_count - f0) / 50)


if __name__ == '__main__':
    worst = 0
    args = [int(a) for a in sys.argv[1:]]
    for th in args or list(range(0, 256, 18)):
        s = boot(th, stop=True)
        run_to_halt(s)
        worst = max(worst, compare(s, 'single'))
    if not args:
        for secs in (7.3, 16.1, 33.7):       # the last one wraps THETA
            # the screen depends on the frames before (shade hysteresis):
            # count the frames and replay them on the model
            s = boot()
            prev, steps = 0, 0
            for _ in range(int(secs * 50)):
                s.run(duration=0.02)
                cur = s.read(THETA_A, 1)[0]
                steps += ((cur - prev) & 255) // 2
                prev = cur
            s.write(STOPF_A, b'\x01')        # finish the current frame, halt
            run_to_halt(s)
            steps += ((s.read(THETA_A, 1)[0] - prev) & 255) // 2
            d = model.Display(BG, PAT, RAMP, BGDOM)
            for n in range(steps + 1):
                exp = d.frame(n & 127)
            worst = max(worst, compare(s, f'free run ({steps + 1} frames)', exp))
        print(f'frame rate (one orbit): {orbit_fps():.2f} fps')
    print('PASS' if worst == 0 else 'FAIL')
