/*
 * Encoder bench (17 Dec 2026, h3-speed): triple-digit candidate vs the paired
 * encoder (library _faceIjkToH3) vs the digit-by-digit encoder, same cells.
 * usage: tb MODE RES     MODE = triple | paired | digit | none (setup only)
 * Setup (latLngToCell + _h3ToFaceIjk) is in every mode; subtract the `none` run.
 * Prints ns per call and the xor sink (equal sinks = same outputs).
 */
#define main triple_exact_main
#include "triple_exact.c"
#undef main

#include <time.h>

static double nowSec(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec * 1e-9;
}

#define NCELLS 200000
#define REPS 5
static FaceIJK cells[NCELLS];

int main(int argc, char **argv) {
    if (argc < 3) return 2;
    const char *mode = argv[1];
    int res = atoi(argv[2]);
    buildTables();
    srand(20251216u);
    for (int n = 0; n < NCELLS; n++) {
        LatLng ll;
        setGeoDegs(&ll, urand() * 170.0 - 85.0, urand() * 360.0 - 180.0);
        H3Index cell;
        H3_EXPORT(latLngToCell)(&ll, res, &cell);
        _h3ToFaceIjk(cell, &cells[n]);
    }
    H3Index sink = 0;
    double t0 = nowSec();
    int which = strcmp(mode, "triple") == 0 ? 0 : strcmp(mode, "paired") == 0 ? 1
              : strcmp(mode, "digit") == 0 ? 2 : 3;
    if (which != 3) {
        for (int rep = 0; rep < REPS; rep++) {
            for (int n = 0; n < NCELLS; n++) {
                H3Index h;
                if (which == 0) h = tripleFaceIjkToH3(&cells[n], res);
                else if (which == 1) h = _faceIjkToH3(&cells[n], res);
                else h = _faceIjkToH3Digitwise(&cells[n], res);
                sink ^= h;
            }
        }
    }
    double t1 = nowSec();
    printf("%s res=%d ns_per_call=%.1f sink=%llx\n", mode, res,
           which == 3 ? 0.0 : (t1 - t0) * 1e9 / (REPS * (double)NCELLS),
           (unsigned long long)sink);
    return 0;
}
