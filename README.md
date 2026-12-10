# Spectra Sphere

A Z80 ray tracer for the **ZX Spectrum 48K**: two spheres orbit above a checkerboard plane against a synthwave sunset. The spheres are rendered every frame, while the background is stored as a complete Spectrum screen.

## Demo

[![Spectra Sphere — animated preview](assets/spectra-sphere.gif)](assets/spectra-sphere.mp4)

## Quick start

1. Download [raydemo.tap](raydemo.tap).
2. Open the tape image in a ZX Spectrum emulator in **48K** mode.
3. Enter `LOAD ""` and start tape playback if the emulator does not start it automatically.

The demo starts automatically once loaded. Running the included TAP image requires neither Python nor an assembler.

## How the renderer works

- The screen is **256 × 192** pixels. The main tracing grid is **64 × 48**, with one ray per 4 × 4 pixel block.
- Cells along sphere edges are refined to **2 × 2** pixel blocks, using 16 rays per 8 × 8 cell.
- Ray–sphere intersections use finite differences in 16-bit fixed point: two 16-bit additions per ray. The scale is chosen per orbit phase, and the start of every ray row stays exact in 32 bits.
- Shading uses a normal map with 64 shade levels per sphere. For every orbit phase, `gen.py` fits the surface normal of each sphere as an affine function of the cell position. The Z80 evaluates the fit with additions only and looks the shade up in a 32 × 32 table. Inside a sphere, every other cell of a row takes the mean shade of its neighbours.
- Ordered Bayer dithering blends `INK` and `PAPER` colors within each Spectrum attribute cell.
- Only cells whose state has changed are redrawn. The background is restored from the saved screen.
- Geometry tables cover 128 phases of a full orbit. A reference Python model allows byte-for-byte comparison with the Z80 output.
- The demo runs at about 8 frames per second on average, and at about 5.3 frames per second at the slowest point, when a sphere passes close to the camera (measured in emulation).

## Building from source

You will need **Python 3** and **sjasmplus 1.24.x**. Add `sjasmplus` to your `PATH` and run the commands from the repository root.

Install the dependencies for background generation and screenshots:

```sh
python -m pip install numpy Pillow
```

Prebuilt `.bin` tables are included in the repository. To rebuild the demo using them:

```sh
sjasmplus raytrace.z80
python make_tap.py
```

This produces `raydemo.bin` and the loadable tape image `raydemo.tap`.

After changing the scene, background, or color tables, run the relevant generator before rebuilding:

```sh
python gen_dither.py
python gen.py
sjasmplus raytrace.z80
python make_tap.py
```

`gen_dither.py` generates the background and color tables. `gen.py` generates the geometry and shading tables.

## Verification and tools

Headless execution and verification require the `zx` Python emulator:

```sh
python -m pip install zx
python verify.py
```

`verify.py` compares all 6912 screen bytes, including attributes, against `model.py`. It checks individual phases and continuous animation, then measures the average frame rate over a full orbit. A successful check ends with `PASS`.

To check specific `THETA` angle values:

```sh
python verify.py 0 32 90
```

To save a screenshot to `frame.png` after three seconds of emulation:

```sh
python run.py 3
```

For T-state profiling, first set the `SJASM` variable in `zprof.py` to the path of your `sjasmplus` executable, then run:

```sh
python zprof.py 128
```

By default, the profiler covers one full orbit: 128 frames.

## Project files

| File | Purpose |
| --- | --- |
| [`raytrace.z80`](raytrace.z80) | Z80 renderer and demo source code |
| [`raydemo.tap`](raydemo.tap) | Ready-to-load tape image for the ZX Spectrum 48K |
| [`raydemo.bin`](raydemo.bin) | Assembled code and tables |
| [`model.py`](model.py) | Reference integer model of the renderer |
| [`gen.py`](gen.py) | Geometry and math table generation |
| [`gen_dither.py`](gen_dither.py) | Background, dithering, and color table generation |
| [`make_tap.py`](make_tap.py) | Packages the code, shading tables, and background into a TAP image with a BASIC loader |
| [`verify.py`](verify.py) | Byte-for-byte model comparison and frame-rate measurement |
| [`run.py`](run.py) | Headless emulation and screenshot capture |
| [`zprof.py`](zprof.py) | Z80 T-state execution profiler |
| `phtab.bin`, `exptab.bin`, `nmtab.bin` | Geometry and shading tables (`nmtab.bin`: normal map and per-phase shading fits) |
| `gtab.bin`, `sqt.bin` | Tables of the earlier shading, still included in the image but no longer used |
| `bg.bin`, `bgdom.bin`, `pattab.bin`, `ramptab.bin` | Background and color tables |
| [`assets/spectra-sphere.mp4`](assets/spectra-sphere.mp4) | Full demo video |
