# Cymatics

[![license MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)
![C++ 17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)
![Qt 6](https://img.shields.io/badge/Qt-6-41CD52?logo=qt&logoColor=white)

[![GitHub Sponsors](https://img.shields.io/github/sponsors/makarov-mm?style=flat&logo=github)](https://github.com/sponsors/makarov-mm)
[![LinkedIn](https://img.shields.io/badge/LinkedIn-0A66C2?logo=linkedin&logoColor=white)](https://www.linkedin.com/in/makarov-mm/)
[![Threads](https://img.shields.io/badge/Threads-000000?logo=threads&logoColor=white)](https://www.threads.net/@m.m.makarov)
[![Instagram](https://img.shields.io/badge/Instagram-E4405F?logo=instagram&logoColor=white)](https://www.instagram.com/m.m.makarov/)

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

## License

MIT License

Copyright (c) 2026 Mykhailo Makarov

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

## Support

If you found this project interesting or useful, you can [support my work on GitHub Sponsors](https://github.com/sponsors/makarov-mm).