/*
    The Moon's position (CalcMoon of astronomy.c) with libq, for USE_LIBQ:
    https://github.com/PeterNeiss/libq

    E. W. Brown's lunar theory in the form of Montenbruck and Pfleger. Phases are
    counted in turns, on a grid that wraps exactly after one, and amplitudes in
    arcseconds.
*/
#include <array>
#include <cstdint>
#include <limits>

#include <q/id.hpp>
#include <q/math.hpp>
#include <q/units.hpp>
#include <q/units/math.hpp>

namespace q::units
{
    inline constexpr auto turn = unit<"tr", 2_q * pi * si::radian>;
    /* KM_PER_AU of astronomy.h, 9 m shorter than the unit's definition of 2012. */
    inline constexpr auto old_au = unit<"AU", 149597870.69098932_q * si::kilo(si::metre)>;
}

namespace
{
    using namespace q::literals;
    using q::id;
    using q::mul;
    using q::per;
    using q::si::arcsecond;
    using q::units::turn;

    /* Julian centuries since J2000, to a microsecond. (Past 50 the Sun's factor grows out of its range.) */
    using centuries = id<"[-50..50] 0x1p-52 round_half_away">;
    using phase = id<"[0..1) 0x1p-44 [tr] wrap|round_half_away">;
    /* A sine or cosine times a factor near 1, or a product of such. */
    using wave = id<"[-1.5..1.5] 0x1p-34 clamp|round_half_away">;
    /* A sum of periodic terms. */
    using seconds = id<"[-60000..60000] 0x1p-36 [arcsec] clamp|round_half_away">;

    template <class Angle>
    auto sine(Angle a) { return q::math::sin<per<(1LL << 42)>>(phase{a}, q::round_half_away); }
    template <class Angle>
    auto cosine(Angle a) { return q::math::cos<per<(1LL << 42)>>(phase{a}, q::round_half_away); }

    struct complex
    {
        wave re{1}, im{0};

        [[gnu::always_inline]] friend inline complex operator*(const complex &a, const complex &b)
        {
            return {wave{a.re * b.re - a.im * b.im}, wave{a.im * b.re + a.re * b.im}};
        }
    };

    /* The powers of one argument's rotation. */
    struct harmonics
    {
        std::array<complex, 13> power; /* from -6 to 6 */

        harmonics(phase argument, wave factor, int most)
        {
            const complex first{mul<wave>(cosine(argument), factor), mul<wave>(sine(argument), factor)};
            complex p = first;
            for (int j = 1; j <= most; ++j)
            {
                power[static_cast<std::size_t>(6 + j)] = p;
                power[static_cast<std::size_t>(6 - j)] = {p.re, wave{-p.im}};
                p = p * first;
            }
        }
        const complex &operator[](int j) const { return power[static_cast<std::size_t>(6 + j)]; }
    };

    /* An amplitude in arcseconds, for the longitude, the argument of latitude,
       the factor of the latitude and the parallax; and the multiples of the
       Moon's anomaly l, the Sun's anomaly l', the argument of latitude F and the
       elongation D. */
    using amplitude = id<"[-30000..30000] 1/10000 round_half_away">;
    struct term
    {
        amplitude longitude, latitude, factor, parallax;
        std::int8_t multiple[4];
    };
    constexpr term solar_terms[] = {
        {    13.9020,     14.0600,  -0.0010,    0.2607, { 0,  0,  0,  4}},
        {     0.4030,     -4.0100,   0.3940,    0.0023, { 0,  0,  0,  3}},
        {  2369.9120,   2373.3600,   0.6010,   28.2333, { 0,  0,  0,  2}},
        {  -125.1540,   -112.7900,  -0.7250,   -0.9781, { 0,  0,  0,  1}},
        {     1.9790,      6.9800,  -0.4450,    0.0433, { 1,  0,  0,  4}},
        {   191.9530,    192.7200,   0.0290,    3.0861, { 1,  0,  0,  2}},
        {    -8.4660,    -13.5100,   0.4550,   -0.1093, { 1,  0,  0,  1}},
        { 22639.5000,  22609.0700,   0.0790,  186.5398, { 1,  0,  0,  0}},
        {    18.6090,      3.5900,  -0.0940,    0.0118, { 1,  0,  0, -1}},
        { -4586.4650,  -4578.1300,  -0.0770,   34.3117, { 1,  0,  0, -2}},
        {     3.2150,      5.4400,   0.1920,   -0.0386, { 1,  0,  0, -3}},
        {   -38.4280,    -38.6400,   0.0010,    0.6008, { 1,  0,  0, -4}},
        {    -0.3930,     -1.4300,  -0.0920,    0.0086, { 1,  0,  0, -6}},
        {    -0.2890,     -1.5900,   0.1230,   -0.0053, { 0,  1,  0,  4}},
        {   -24.4200,    -25.1000,   0.0400,   -0.3000, { 0,  1,  0,  2}},
        {    18.0230,     17.9300,   0.0070,    0.1494, { 0,  1,  0,  1}},
        {  -668.1460,   -126.9800,  -1.3020,   -0.3997, { 0,  1,  0,  0}},
        {     0.5600,      0.3200,  -0.0010,   -0.0037, { 0,  1,  0, -1}},
        {  -165.1450,   -165.0600,   0.0540,    1.9178, { 0,  1,  0, -2}},
        {    -1.8770,     -6.4600,  -0.4160,    0.0339, { 0,  1,  0, -4}},
        {     0.2130,      1.0200,  -0.0740,    0.0054, { 2,  0,  0,  4}},
        {    14.3870,     14.7800,  -0.0170,    0.2833, { 2,  0,  0,  2}},
        {    -0.5860,     -1.2000,   0.0540,   -0.0100, { 2,  0,  0,  1}},
        {   769.0160,    767.9600,   0.1070,   10.1657, { 2,  0,  0,  0}},
        {     1.7500,      2.0100,  -0.0180,    0.0155, { 2,  0,  0, -1}},
        {  -211.6560,   -152.5300,   5.6790,   -0.3039, { 2,  0,  0, -2}},
        {     1.2250,      0.9100,  -0.0300,   -0.0088, { 2,  0,  0, -3}},
        {   -30.7730,    -34.0700,  -0.3080,    0.3722, { 2,  0,  0, -4}},
        {    -0.5700,     -1.4000,  -0.0740,    0.0109, { 2,  0,  0, -6}},
        {    -2.9210,    -11.7500,   0.7870,   -0.0484, { 1,  1,  0,  2}},
        {     1.2670,      1.5200,  -0.0220,    0.0164, { 1,  1,  0,  1}},
        {  -109.6730,   -115.1800,   0.4610,   -0.9490, { 1,  1,  0,  0}},
        {  -205.9620,   -182.3600,   2.0560,    1.4437, { 1,  1,  0, -2}},
        {     0.2330,      0.3600,   0.0120,   -0.0025, { 1,  1,  0, -3}},
        {    -4.3910,     -9.6600,  -0.4710,    0.0673, { 1,  1,  0, -4}},
        {     0.2830,      1.5300,  -0.1110,    0.0060, { 1, -1,  0,  4}},
        {    14.5770,     31.7000,  -1.5400,    0.2302, { 1, -1,  0,  2}},
        {   147.6870,    138.7600,   0.6790,    1.1528, { 1, -1,  0,  0}},
        {    -1.0890,      0.5500,   0.0210,    0.0000, { 1, -1,  0, -1}},
        {    28.4750,     23.5900,  -0.4430,   -0.2257, { 1, -1,  0, -2}},
        {    -0.2760,     -0.3800,  -0.0060,   -0.0036, { 1, -1,  0, -3}},
        {     0.6360,      2.2700,   0.1460,   -0.0102, { 1, -1,  0, -4}},
        {    -0.1890,     -1.6800,   0.1310,   -0.0028, { 0,  2,  0,  2}},
        {    -7.4860,     -0.6600,  -0.0370,   -0.0086, { 0,  2,  0,  0}},
        {    -8.0960,    -16.3500,  -0.7400,    0.0918, { 0,  2,  0, -2}},
        {    -5.7410,     -0.0400,   0.0000,   -0.0009, { 0,  0,  2,  2}},
        {     0.2550,      0.0000,   0.0000,    0.0000, { 0,  0,  2,  1}},
        {  -411.6080,     -0.2000,   0.0000,   -0.0124, { 0,  0,  2,  0}},
        {     0.5840,      0.8400,   0.0000,    0.0071, { 0,  0,  2, -1}},
        {   -55.1730,    -52.1400,   0.0000,   -0.1052, { 0,  0,  2, -2}},
        {     0.2540,      0.2500,   0.0000,   -0.0017, { 0,  0,  2, -3}},
        {     0.0250,     -1.6700,   0.0000,    0.0031, { 0,  0,  2, -4}},
        {     1.0600,      2.9600,  -0.1660,    0.0243, { 3,  0,  0,  2}},
        {    36.1240,     50.6400,  -1.3000,    0.6215, { 3,  0,  0,  0}},
        {   -13.1930,    -16.4000,   0.2580,   -0.1187, { 3,  0,  0, -2}},
        {    -1.1870,     -0.7400,   0.0420,    0.0074, { 3,  0,  0, -4}},
        {    -0.2930,     -0.3100,  -0.0020,    0.0046, { 3,  0,  0, -6}},
        {    -0.2900,     -1.4500,   0.1160,   -0.0051, { 2,  1,  0,  2}},
        {    -7.6490,    -10.5600,   0.2590,   -0.1038, { 2,  1,  0,  0}},
        {    -8.6270,     -7.5900,   0.0780,   -0.0192, { 2,  1,  0, -2}},
        {    -2.7400,     -2.5400,   0.0220,    0.0324, { 2,  1,  0, -4}},
        {     1.1810,      3.3200,  -0.2120,    0.0213, { 2, -1,  0,  2}},
        {     9.7030,     11.6700,  -0.1510,    0.1268, { 2, -1,  0,  0}},
        {    -0.3520,     -0.3700,   0.0010,   -0.0028, { 2, -1,  0, -1}},
        {    -2.4940,     -1.1700,  -0.0030,   -0.0017, { 2, -1,  0, -2}},
        {     0.3600,      0.2000,  -0.0120,   -0.0043, { 2, -1,  0, -4}},
        {    -1.1670,     -1.2500,   0.0080,   -0.0106, { 1,  2,  0,  0}},
        {    -7.4120,     -6.1200,   0.1170,    0.0484, { 1,  2,  0, -2}},
        {    -0.3110,     -0.6500,  -0.0320,    0.0044, { 1,  2,  0, -4}},
        {     0.7570,      1.8200,  -0.1050,    0.0112, { 1, -2,  0,  2}},
        {     2.5800,      2.3200,   0.0270,    0.0196, { 1, -2,  0,  0}},
        {     2.5330,      2.4000,  -0.0140,   -0.0212, { 1, -2,  0, -2}},
        {    -0.3440,     -0.5700,  -0.0250,    0.0036, { 0,  3,  0, -2}},
        {    -0.9920,     -0.0200,   0.0000,    0.0000, { 1,  0,  2,  2}},
        {   -45.0990,     -0.0200,   0.0000,   -0.0010, { 1,  0,  2,  0}},
        {    -0.1790,     -9.5200,   0.0000,   -0.0833, { 1,  0,  2, -2}},
        {    -0.3010,     -0.3300,   0.0000,    0.0014, { 1,  0,  2, -4}},
        {    -6.3820,     -3.3700,   0.0000,   -0.0481, { 1,  0, -2,  2}},
        {    39.5280,     85.1300,   0.0000,   -0.7136, { 1,  0, -2,  0}},
        {     9.3660,      0.7100,   0.0000,   -0.0112, { 1,  0, -2, -2}},
        {     0.2020,      0.0200,   0.0000,    0.0000, { 1,  0, -2, -4}},
        {     0.4150,      0.1000,   0.0000,    0.0013, { 0,  1,  2,  0}},
        {    -2.1520,     -2.2600,   0.0000,   -0.0066, { 0,  1,  2, -2}},
        {    -1.4400,     -1.3000,   0.0000,    0.0014, { 0,  1, -2,  2}},
        {     0.3840,     -0.0400,   0.0000,    0.0000, { 0,  1, -2, -2}},
        {     1.9380,      3.6000,  -0.1450,    0.0401, { 4,  0,  0,  0}},
        {    -0.9520,     -1.5800,   0.0520,   -0.0130, { 4,  0,  0, -2}},
        {    -0.5510,     -0.9400,   0.0320,   -0.0097, { 3,  1,  0,  0}},
        {    -0.4820,     -0.5700,   0.0050,   -0.0045, { 3,  1,  0, -2}},
        {     0.6810,      0.9600,  -0.0260,    0.0115, { 3, -1,  0,  0}},
        {    -0.2970,     -0.2700,   0.0020,   -0.0009, { 2,  2,  0, -2}},
        {     0.2540,      0.2100,  -0.0030,    0.0000, { 2, -2,  0, -2}},
        {    -0.2500,     -0.2200,   0.0040,    0.0014, { 1,  3,  0, -2}},
        {    -3.9960,      0.0000,   0.0000,    0.0004, { 2,  0,  2,  0}},
        {     0.5570,     -0.7500,   0.0000,   -0.0090, { 2,  0,  2, -2}},
        {    -0.4590,     -0.3800,   0.0000,   -0.0053, { 2,  0, -2,  2}},
        {    -1.2980,      0.7400,   0.0000,    0.0004, { 2,  0, -2,  0}},
        {     0.5380,      1.1400,   0.0000,   -0.0141, { 2,  0, -2, -2}},
        {     0.2630,      0.0200,   0.0000,    0.0000, { 1,  1,  2,  0}},
        {     0.4260,      0.0700,   0.0000,   -0.0006, { 1,  1, -2, -2}},
        {    -0.3040,      0.0300,   0.0000,    0.0003, { 1, -1,  2,  0}},
        {    -0.3720,     -0.1900,   0.0000,   -0.0027, { 1, -1, -2,  2}},
        {     0.4180,      0.0000,   0.0000,    0.0000, { 0,  0,  4,  0}},
        {    -0.3300,     -0.0400,   0.0000,    0.0000, { 3,  0,  2,  0}},
    };

    /* A sum of the terms, exact: steps of 1/10000 times 2^-34. The amplitudes keep it in its range. */
    using sum = id<"[-50000..50000] 1/171798691840000 [arcsec] unsafe">;
    consteval bool sums_fit()
    {
        const auto fits = [](auto column, double most = 0)
        {
            for (const term &x : solar_terms)
                most += 1.5 * q::math::abs(x.*column).template to<double>();
            return most < 50000;
        };
        return fits(&term::longitude) && fits(&term::latitude) && fits(&term::factor) && fits(&term::parallax, 3422.7);
    }
    static_assert(sums_fit());

    using small_amplitude = id<"[-1000..1000] 1/1000 round_half_away">;
    struct node_term
    {
        small_amplitude latitude;
        std::int8_t multiple[4];
    };
    constexpr node_term node_terms[] = {
        {-526.069, { 0, 0, 1, -2}}, {-3.352, { 0, 0, 1, -4}}, { 44.297, { 1,  0, 1, -2}},
        {  -6.000, { 1, 0, 1, -4}}, {20.599, {-1, 0, 1,  0}}, {-30.598, {-1,  0, 1, -2}},
        { -24.649, {-2, 0, 1,  0}}, {-2.000, {-2, 0, 1, -2}}, {-22.571, { 0,  1, 1, -2}},
        {  10.985, { 0, -1, 1, -2}},
    };

    /* The constants of the theory on binary steps: a decimal one would make each rounding a division, not a shift.
       Written with _q they are exact: the nearest double of 1336.85522467 is off by a millionth of an arcsecond in
       10 centuries. */
    using epoch = id<"[0..1] 0x1p-48 round_half_away">;
    using rate = id<"[-1400..1400] 0x1p-48 round_half_away">;
    using drift = id<"[-1/1024..1/1024] 0x1p-56 round_half_away">;
    using weight = id<"[-100..100] 0x1p-36 round_half_away">;
    using slight = id<"[-1/256..1/256] 0x1p-52 round_half_away">;

    using radians = id<"[-1..7] 0x1p-41 [rad] round_half_away">;

    struct position
    {
        radians longitude, latitude;
        id<"[0..1/2] 0x1p-52 [AU] clamp|round_half_away"> distance;
    };

    position moon(centuries t)
    {
        using square_centuries = id<"[-2500..2500] 0x1p-40 round_half_away">;
        const square_centuries t2 = mul<square_centuries>(t, t);
        const auto periodic = [t](epoch at, rate per_century) { return sine((at + per_century * t) * turn); };
        const auto mean = [t, t2](epoch at, rate per_century, drift per_square)
        { return phase{(at + per_century * t + per_square * t2) * turn}; };

        /* Long periods */
        const auto s1 = periodic(0.19833_q, 0.05611_q);
        const auto s2 = periodic(0.27869_q, 0.04508_q);
        const auto s3 = periodic(0.16827_q, -0.36903_q);
        const auto s4 = periodic(0.34734_q, -5.37261_q);
        const auto s5 = periodic(0.10498_q, -5.37899_q);
        const auto s6 = periodic(0.42681_q, -0.41855_q);
        const auto s7 = periodic(0.14943_q, -5.37511_q);
        const auto common = weight{0.31_q} * s2 + weight{14.27_q} * s3;
        const seconds dl0{(weight{0.84_q} * s1 + common + weight{7.26_q} * s4 + weight{0.28_q} * s5
                           + weight{0.24_q} * s6) * arcsecond};
        const seconds dl{(weight{2.94_q} * s1 + common + weight{9.34_q} * s4 + weight{1.12_q} * s5
                          + weight{0.83_q} * s6) * arcsecond};
        const seconds dls{(weight{-6.40_q} * s1 + weight{-1.89_q} * s6) * arcsecond};
        const seconds df{(weight{0.21_q} * s1 + common + weight{-88.70_q} * s4 + weight{-15.30_q} * s5
                          + weight{0.24_q} * s6 + weight{-1.86_q} * s7) * arcsecond};
        const id<"[-1..1] 0x1p-50 round_half_away"> dgam{slight{-3332e-9_q} * periodic(0.59734_q, -5.37261_q)
                                                         + slight{-539e-9_q} * periodic(0.35498_q, -5.37899_q)
                                                         + slight{-64e-9_q} * periodic(0.39943_q, -5.37511_q)};

        /* The Moon's mean longitude, and the four arguments */
        const phase l0{mean(0.60643382_q, 1336.85522467_q, -0.00000313_q) + phase{dl0}};
        const phase l{mean(0.37489701_q, 1325.55240982_q, 0.00002565_q) + phase{dl}};
        const phase ls{mean(0.99312619_q, 99.99735956_q, -0.00000044_q) + phase{dls}};
        const phase f{mean(0.25909118_q, 1342.22782980_q, -0.00000892_q) + phase{df}};
        const phase d{mean(0.82736186_q, 1236.85308708_q, -0.00000397_q) + phase{dl0 - dls}};
        const wave node_factor{1.000002708_q + 139.978_q * dgam};
        const harmonics argument[4] = {
            {l, wave{1.000002208_q}, 4},
            {ls, wave{0.997504612_q - 0.002495388_q * t}, 3},
            {f, node_factor, 4},
            {d, wave{1_q}, 6},
        };
        /* (The first factor as it is: a product with 1 costs as much as any.) */
        const auto product = [&](const std::int8_t (&multiple)[4]) {
            int k = 0;
            while (multiple[k] == 0)
                ++k;
            complex p = argument[k][multiple[k]];
            while (++k < 4)
                if (multiple[k] != 0)
                    p = p * argument[k][multiple[k]];
            return p;
        };

        /* Perturbations by the Sun */
        sum longitude{0_q * arcsecond}, latitude{0_q * arcsecond}, factor{0_q * arcsecond};
        sum parallax{3422.7_q * arcsecond}, node{0_q * arcsecond};
        for (const term &x : solar_terms)
        {
            const complex p = product(x.multiple);
            longitude += x.longitude * p.im * arcsecond;
            latitude += x.latitude * p.im * arcsecond;
            factor += x.factor * p.re * arcsecond;
            parallax += x.parallax * p.re * arcsecond;
        }
        for (const node_term &x : node_terms)
            node += x.latitude * product(x.multiple).im * arcsecond;

        /* Perturbations by the planets */
        const auto planet = [&](weight amplitude, epoch at, rate per_century)
        { return amplitude * periodic(at, per_century); };
        const seconds planets{(planet(0.82_q, 0.7736_q, -62.5512_q) + planet(0.31_q, 0.0466_q, -125.1025_q)
                               + planet(0.35_q, 0.5785_q, -25.1042_q) + planet(0.66_q, 0.4591_q, 1335.8075_q)
                               + planet(0.64_q, 0.3130_q, -91.5680_q) + planet(1.14_q, 0.1480_q, 1331.2898_q)
                               + planet(0.21_q, 0.5918_q, 1056.5859_q) + planet(0.44_q, 0.5784_q, 1322.8595_q)
                               + planet(0.24_q, 0.2275_q, -5.7374_q) + planet(0.28_q, 0.2965_q, 2.6929_q)
                               + planet(0.33_q, 0.3132_q, 6.3368_q))
                              * arcsecond};

        const phase s{f + phase{seconds{latitude}}};
        const seconds inclination{node_factor * (18519.7_q * arcsecond + seconds{factor})};
        const seconds beta{inclination * sine(s) - 6.24_q * sine(s * 3_q) * arcsecond + seconds{node}};

        /* The distance from the parallax, the angle that the Earth's radius fills: that radius in AU, over 0.999953253,
           times a radian in arcseconds. */
        constexpr id<"[8..9] 0x1p-44 round_half_away"> radius{8.794554404228934_q};
        using parallax_seconds = id<"[2000..5000] 0x1p-36 clamp|round_half_away">;
        using au = decltype(position::distance)::rep;
        using narrow_seconds = id<"[-30000..30000] 0x1p-30 [arcsec] clamp|round_half_away">;
        return {q::value_cast<radians>(phase{l0 + phase{seconds{longitude} + planets}}),
                q::value_cast<radians>(narrow_seconds{beta}),
                div<au>(radius, parallax_seconds{parallax.numerical_value_in(arcsecond)}) * q::units::old_au};
    }
}

extern "C" void CalcMoon_libq(double centuries_since_j2000, double *geo_eclip_lon, double *geo_eclip_lat,
                              double *distance_au)
{
    using q::si::radian;

    const auto t = centuries::try_make(centuries_since_j2000);
    if (!t) /* no number, or more than 5000 years from J2000 */
    {
        *geo_eclip_lon = *geo_eclip_lat = *distance_au = std::numeric_limits<double>::quiet_NaN();
        return;
    }
    const position p = moon(*t);

    *geo_eclip_lon = p.longitude.numerical_value_in(radian).to<double>();
    *geo_eclip_lat = p.latitude.numerical_value_in(radian).to<double>();
    *distance_au = p.distance.numerical_value_in(q::units::old_au).to<double>();
}
