# Cymatics

Chladni figures in real time: sand on a vibrating plate migrates to the nodal
lines of a standing wave, where the plate stands still, and assembles into the
classic resonance patterns.

![preview](preview.png)

## Physics

The plate is modeled as a standing wave `s(x, y)`.

- **Square plate** (free-edge approximation):
  `s = cos(nπx)·cos(mπy) + mix · cos(mπx)·cos(nπy)`, with `mix ∈ [-1, 1]`
  blending the two degenerate modes.
- **Circular plate**: Bessel modes `J_n(k·r)·cos(nθ)`. The zeros of `J_n`
  (which set `k`) are found numerically at runtime via `std::cyl_bessel_j` —
  scan for sign changes, then bisection.

Each sand particle receives a random kick proportional to the local vibration
amplitude `|s|` and drifts down the gradient of `s²`. High-amplitude regions
shake particles loose, nodal lines trap them. Particles that fall off the plate
are re-poured at a random spot.

Rendering: particles are deposited into a float accumulation buffer with
per-frame decay (trails) and tone-mapped with `1 - exp(-x)`.

## Controls

| Control | Effect |
|---|---|
| Plate | square / circular |
| Mode n, m | mode indices (0–16) |
| Mix | blend of the swapped mode |
| Particles | 10k – 1.5M |
| Vibration | random-kick amplitude |
| Drift force | gradient descent strength |
| Trail decay / Exposure | accumulation look |
| Animate mode mix | morphs patterns continuously |
| Randomize mode | random n, m, mix |

## Build

```
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

Requires Qt6 (`qt6-base-dev` on Debian/Ubuntu, Qt online installer on
Windows/macOS). C++17, Qt6 Widgets only, no other dependencies. Multithreaded
on `std::thread`.

## Debug frame dump

Set `DUMP_FRAMES=N`: the app renders N frames headlessly, saves `dump.png` to
the working directory and exits. Useful with `QT_QPA_PLATFORM=offscreen` for
CI-style testing and README screenshots.
