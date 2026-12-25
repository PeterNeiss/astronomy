# The Moon's position on libq

The branch `libq` of this fork can compute `CalcMoon` of `astronomy.c`, the
Moon's ecliptic position from Brown's theory, with
[libq](https://github.com/PeterNeiss/libq), a C++26 library for numbers whose
range and step size are part of the type. It is an experiment and not connected
with the Astronomy Engine project.

`USE_LIBQ` selects [`moon_libq.cpp`](../moon_libq.cpp). Phases are counted in
turns, on a grid that wraps exactly after one, and the terms are in arcseconds:

```cpp
using phase = id<"[0..1) 0x1p-44 [tr] wrap|round_half_away">;

const phase l0{mean(0.60643382_q, 1336.85522467_q, -0.00000313_q) + phase{dl0}};
```

## Results

The largest error against the same formulas in 50 decimal digits
([`check.py`](check.py)), at 401 times from 2000 years before J2000 to 2000 after:

| | longitude | latitude | distance | time per call |
|---|---|---|---|---|
| C, `double` | 9·10⁻⁶ ″ | 6·10⁻⁷ ″ | 0.7 mm | 0.4 µs |
| libq | 1·10⁻⁶ ″ | 6·10⁻⁷ ″ | 1 mm | 1.0 µs |

- **The steps are chosen for the accuracy of the C code**: 2⁻³⁴ for a sine. Its error is
  the same at all times, while the C code's grows with the distance from J2000: within a
  century the C code is the better one, by 3 times in longitude, and at 5000 years libq,
  by 18. The theory itself is good to a few arcseconds.
- **Where the time goes.** The same algorithm in fixed point by hand takes 0.8 µs: a
  product of two numbers with 34 binary digits after the point takes 128 bits, where a
  `double` drops the low half. The first port took 166 µs. Most of that was the
  library's, but these were the port's own: more digits than the theory has, decimal
  constants among binary numbers, products with 1, and conversions of the results.
- **Times.** More than 5000 years from J2000 it gives NaN, where the C code computes on.
- The results are the same bits with every compiler and every option. Those of the C code
  change in 9 of 10 calls with `-mfma`.
- The file compiles in about 17 s.
- **The project's tests.** Of 43 tests that run without further data, 39 pass with
  both, 1210 lunar and 1180 solar eclipses among them. `moon`, `barystate`,
  `lagrange` and `ecliptic` pass with C alone: their limits are the C code's own
  largest deviations to four digits (5.335·10⁻⁵ against libq's 5.374·10⁻⁵), or
  its own last digits.

## Run

It needs a libq newer than 0.15.0; [`CMakeLists.txt`](CMakeLists.txt) names the commit.

```bash
cmake -B build -S source/c/libq -DCMAKE_C_COMPILER=gcc-16 -DCMAKE_CXX_COMPILER=g++-16 \
      -DCMAKE_CXX_STANDARD=26 -DCMAKE_BUILD_TYPE=Release
cmake --build build && ctest --test-dir build -V
build/compare time
```
