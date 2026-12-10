# zprof.py [frames] - exact T-state profile of raydemo.bin, instruction by
# instruction, over whole rendered frames (default 128 = one full orbit).
# Assembles raytrace.z80 with --sym into a temp file for the labels.
#   INCLUSIVE: routine time with its callees, calls per frame, T per call
#   EXCLUSIVE: time per label (local labels split routines into parts)
import os, sys, bisect, collections, subprocess, tempfile
import verify as v

SJASM = (r'C:\Users\alexey.borisov\AppData\Local\Temp\sjasm'
         r'\sjasmplus-1.24.1.win\sjasmplus.exe')
FRAME_T = 69888                     # T states per 1/50 s on the 48K

symf = os.path.join(tempfile.gettempdir(), 'raydemo_sym.txt')
subprocess.run([SJASM, '--nologo', '--sym=' + symf, 'raytrace.z80'],
               check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
syms = {}
for ln in open(symf):
    name, _, val = ln.split()
    name = name.rstrip(':')
    a = int(val, 16)
    if 0x8800 <= a < 0xA000 and name[0] != '_':
        syms.setdefault(a, name)
addrs = sorted(syms)
names = [syms[a] for a in addrs]


def lab(pc):
    i = bisect.bisect_right(addrs, pc) - 1
    return names[i] if i >= 0 else '?'


NF = int(sys.argv[1]) if len(sys.argv) > 1 else 128
MAIN = [a for a in addrs if syms[a] == 'mainloop'][0]
CALLS = {0xCD, 0xC4, 0xCC, 0xD4, 0xDC, 0xE4, 0xEC, 0xF4, 0xFC}
RETS = {0xC9, 0xC0, 0xC8, 0xD0, 0xD8, 0xE0, 0xE8, 0xF0, 0xF8}

s = v.boot(0)
s.run(duration=0.3)


def step():
    s.fetches_limit = 1
    s._run()


while s.pc != MAIN:
    step()
excl, incl, ncall = (collections.Counter() for _ in range(3))
stack, frames, total, cache = [], 0, 0, {}
mem = bytes(s.read(0x8800, 0xA000 - 0x8800))
while frames < NF:
    pc0, sp0, t0 = s.pc, s.sp, s.ticks_since_int
    step()
    dt = s.ticks_since_int - t0
    if dt < 0:
        dt += FRAME_T
    total += dt
    l = cache.get(pc0) or cache.setdefault(pc0, lab(pc0))
    excl[l] += dt
    for c in {l.split('.')[0], *stack}:
        incl[c] += dt
    op = mem[pc0 - 0x8800] if 0x8800 <= pc0 < 0xA000 else 0
    if op in CALLS and s.sp == (sp0 - 2) & 0xFFFF:
        c = lab(s.pc).split('.')[0]
        stack.append(c)
        ncall[c] += 1
    elif op in RETS and s.sp == (sp0 + 2) & 0xFFFF and stack:
        stack.pop()
    if s.pc == MAIN:
        frames += 1
        stack = []

print(f'frames {frames}, avg {total / frames / 1000:.0f}K T/frame, '
      f'{FRAME_T * 50 * frames / total:.2f} fps')
print('\nINCLUSIVE (with callees), K T per frame, calls per frame')
for k, t in incl.most_common():
    print(f'  {k:14s} {t / frames / 1000:7.1f}K {100 * t / total:5.1f}%  '
          f'calls {ncall[k] / frames:7.1f}  {t / max(ncall[k], 1):6.0f} T/call')
print('\nEXCLUSIVE by label, K T per frame')
for k, t in excl.most_common(45):
    print(f'  {k:24s} {t / frames / 1000:7.1f}K {100 * t / total:5.1f}%')
