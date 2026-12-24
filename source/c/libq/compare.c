/* CalcMoon in C and on libq, at times from 2000 years before J2000 to 2000 after: the time and both results per line,
   for check.py. With an argument, it times both. */
#include "../astronomy.c"
#include <time.h>

void CalcMoon_libq(double centuries_since_j2000, double *geo_eclip_lon, double *geo_eclip_lat, double *distance_au);

int main(int argc, char **argv)
{
    double a[3], b[3];
    (void)argv;
    if (argc > 1)
    {
        for (int libq = 0; libq < 2; ++libq)
        {
            const int count = libq ? 1000 : 100000;
            struct timespec start, end;
            double sum = 0;
            clock_gettime(CLOCK_MONOTONIC, &start);
            for (int i = 0; i < count; ++i)
            {
                (libq ? CalcMoon_libq : CalcMoon)(i * 1e-5, &a[0], &a[1], &a[2]);
                sum += a[0];
            }
            clock_gettime(CLOCK_MONOTONIC, &end);
            printf("%-4s %8.2f microseconds (%g)\n", libq ? "libq" : "C",
                   ((end.tv_sec - start.tv_sec) * 1e6 + (end.tv_nsec - start.tv_nsec) / 1e3) / count, sum);
        }
        return 0;
    }
    for (int i = 0; i <= 400; ++i)
    {
        const double t = (i - 200) * 0.1 + i * 1e-5;
        CalcMoon(t, &a[0], &a[1], &a[2]);
        CalcMoon_libq(t, &b[0], &b[1], &b[2]);
        printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", t, a[0], a[1], a[2], b[0], b[1], b[2]);
    }
    return 0;
}
