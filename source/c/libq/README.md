# The Moon's position on libq

The branch `libq` of this fork can compute `CalcMoon` of `astronomy.c`, the
Moon's ecliptic position from Brown's theory, with
[libq](https://github.com/PeterNeiss/libq), a C++26 library for numbers whose
range and step size are part of the type. It is an experiment and not connected
with the Astronomy Engine project.

`USE_LIBQ` selects [`moon_libq.cpp`](../moon_libq.cpp). Phases are counted in
turns, on a grid that wraps exactly after one, and the terms are in arcseconds:

```cpp
using phase = id<"[0..1) 0x1p-50 [tr] wrap|round_half_away">;

const phase l0{(0.60643382_q + 1336.85522467_q * t - 0.00000313_q * t2) * turn + dl0};
```

## Results

The largest error against the same formulas in 50 decimal digits
([`check.py`](check.py)), at 401 times from 2000 years before J2000 to 2000 after:

| | longitude | latitude | distance | time per call |
|---|---|---|---|---|
| C, `double` | 9·10⁻⁶ ″ | 6·10⁻⁷ ″ | 0.7 mm | 0.4 µs |
| libq | 1·10⁻⁸ ″ | 8·10⁻¹⁰ ″ | 0.01 mm | 15 µs |

- **The accuracy is of no practical use:** the theory itself is good to a few
  arcseconds. In C the phase of 26 000 turns and its fraction share one `double`.
- **The time is a real cost,** though a tenth of what it was with libq 0.15.0
  (166 µs): every number has 50 binary digits after the point, so the products
  take 128 bits, and the sines are correctly rounded. The file compiles in about
  20 s.
- **The project's tests.** Of 39 tests that run without further data, 35 pass with
  both, 1210 lunar and 1180 solar eclipses among them. `moon`, `barystate`,
  `lagrange` and `ecliptic` pass with C alone: their limits are the C code's own
  largest deviations to four digits (5.335·10⁻⁵ against libq's 5.3352·10⁻⁵), or
  its own last digits.

## Run

It needs a libq newer than 0.15.0; [`CMakeLists.txt`](CMakeLists.txt) names the commit.

```bash
cmake -B build -S source/c/libq -DCMAKE_C_COMPILER=gcc-16 -DCMAKE_CXX_COMPILER=g++-16 \
      -DCMAKE_CXX_STANDARD=26 -DCMAKE_BUILD_TYPE=Release
cmake --build build && ctest --test-dir build -V
build/compare time
```
