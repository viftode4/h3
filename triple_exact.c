/*
 * Exactness check for a triple-digit encoder (17 Dec 2026, h3-speed).
 *
 * Candidate: _faceIjkToH3 with the digit loop replaced by blocks of three
 * digits. Each block is one table lookup keyed on (a mod 49, b mod 49) for the
 * block's start class, plus a closed-form parent: floor part (from the first
 * step's linear form, divided by 98) + a table offset. Remaining steps (when the
 * resolution is not a multiple of three) use single steps. Post-processing
 * (base cell, pentagon, rotation) is the paired encoder's.
 *
 * Reference: the library's digit-by-digit encoder, _faceIjkToH3Digitwise.
 * Output: "triple_exact: cells=N mismatches=M" plus the first few mismatches.
 *
 * Build: needs the H3 headers (inc/) and libh3.a (lib/) copied next to this file.
 */
#define _POSIX_C_SOURCE 199309L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "baseCells.h"
#include "coordijk.h"
#include "faceijk.h"
#include "h3Index.h"
#include "h3api.h"
#include "latLng.h"

/* digit-by-digit reference (master's encoder), copied from bench.c */
static H3Index refFaceIjkToH3(const FaceIJK *fijk, int res) {
    // initialize the index
    H3Index h = H3_INIT;
    H3_SET_MODE(h, H3_CELL_MODE);
    H3_SET_RESOLUTION(h, res);

    // check for res 0/base cell
    if (res == 0) {
        if (fijk->coord.i > MAX_FACE_COORD || fijk->coord.j > MAX_FACE_COORD ||
            fijk->coord.k > MAX_FACE_COORD) {
            // out of range input
            return H3_NULL;
        }

        H3_SET_BASE_CELL(h, _faceIjkToBaseCell(fijk));
        return h;
    }

    // we need to find the correct base cell FaceIJK for this H3 index;
    // start with the passed in face and resolution res ijk coordinates
    // in that face's coordinate system
    FaceIJK fijkBC = *fijk;

    // build the H3Index from finest res up
    // adjust r for the fact that the res 0 base cell offsets the indexing
    // digits
    CoordIJK *ijk = &fijkBC.coord;
    for (int r = res - 1; r >= 0; r--) {
        CoordIJK lastIJK = *ijk;
        CoordIJK lastCenter;
        if (isResolutionClassIII(r + 1)) {
            // rotate ccw
            _upAp7(ijk);
            lastCenter = *ijk;
            _downAp7(&lastCenter);
        } else {
            // rotate cw
            _upAp7r(ijk);
            lastCenter = *ijk;
            _downAp7r(&lastCenter);
        }

        CoordIJK diff;
        _ijkSub(&lastIJK, &lastCenter, &diff);
        _ijkNormalize(&diff);

        H3_SET_INDEX_DIGIT(h, r + 1, _unitIjkToDigit(&diff));
    }

    // fijkBC should now hold the IJK of the base cell in the
    // coordinate system of the current face

    if (fijkBC.coord.i > MAX_FACE_COORD || fijkBC.coord.j > MAX_FACE_COORD ||
        fijkBC.coord.k > MAX_FACE_COORD) {
        // out of range input
        return H3_NULL;
    }

    // lookup the correct base cell
    int baseCell = _faceIjkToBaseCell(&fijkBC);
    H3_SET_BASE_CELL(h, baseCell);

    // rotate if necessary to get canonical base cell orientation
    // for this base cell
    int numRots = _faceIjkToBaseCellCCWrot60(&fijkBC);
    if (_isBaseCellPentagon(baseCell)) {
        // force rotation out of missing k-axes sub-sequence
        if (_h3LeadingNonZeroDigit(h) == K_AXES_DIGIT) {
            // check for a cw/ccw offset face; default is ccw
            if (_baseCellIsCwOffset(baseCell, fijkBC.face)) {
                h = _h3Rotate60cw(h);
            } else {
                h = _h3Rotate60ccw(h);
            }
        }

        for (int i = 0; i < numRots; i++) h = _h3RotatePent60ccw(h);
    } else {
        for (int i = 0; i < numRots; i++) {
            h = _h3Rotate60ccw(h);
        }
    }

    return h;
}




static int floorDiv(int a, int b) {
    int q = a / b;
    return q - ((a % b != 0) & ((a ^ b) < 0));
}

static void normalize3(int *i, int *j, int *k) {
    if (*i < 0) { *j -= *i; *k -= *i; *i = 0; }
    if (*j < 0) { *i -= *j; *k -= *j; *j = 0; }
    if (*k < 0) { *i -= *k; *j -= *k; *k = 0; }
    int m = *i;
    if (*j < m) m = *j;
    if (*k < m) m = *k;
    *i -= m; *j -= m; *k -= m;
}

/* One digit step. cIII = 1 for class III (odd resolution), 0 for class II.
 * Parent (X, Y) in axial coordinates; the digit is 4i+2j+k of the normalized
 * residual against the step's center. Same arithmetic as the digit-by-digit
 * encoder (aperture-7 up step, then the center). */
static int single(int cIII, int a, int b, int *X, int *Y) {
    int nx, ny, cx, cy;
    if (cIII) {
        nx = 3 * a - b;
        ny = a + 2 * b;
        *X = floorDiv(2 * nx + 7, 14);
        *Y = floorDiv(2 * ny + 7, 14);
        cx = 2 * (*X) + *Y;
        cy = 3 * (*Y) - *X;
    } else {
        nx = 2 * a + b;
        ny = 3 * b - a;
        *X = floorDiv(2 * nx + 7, 14);
        *Y = floorDiv(2 * ny + 7, 14);
        cx = 3 * (*X) - *Y;
        cy = *X + 2 * (*Y);
    }
    int i = a - cx, j = b - cy, k = 0;
    normalize3(&i, &j, &k);
    return 4 * i + 2 * j + k;
}

/* Closed-form floor part of the parent after a triple block starting at class c. */
static void floorPart(int c, int a, int b, int *fx, int *fy) {
    if (c) {
        *fx = floorDiv(2 * (3 * a - b) + 7, 98);
        *fy = floorDiv(2 * (a + 2 * b) + 7, 98);
    } else {
        *fx = floorDiv(2 * (2 * a + b) + 7, 98);
        *fy = floorDiv(2 * (3 * b - a) + 7, 98);
    }
}

/* Table: per start class c and residue key = (a mod 49) * 49 + (b mod 49):
 * the three digits (9 bits) and the parent offset. Built by simulating three
 * single steps at the residue representative (a, b) = (ka, kb) with no quotient. */
static uint16_t DIG[2][49 * 49];
static int OFFX[2][49 * 49], OFFY[2][49 * 49];

static void buildTables(void) {
    for (int c = 0; c < 2; c++) {
        for (int ka = 0; ka < 49; ka++) {
            for (int kb = 0; kb < 49; kb++) {
                int key = ka * 49 + kb;
                int a1, b1, a2, b2, a3, b3;
                int d0 = single(c, ka, kb, &a1, &b1);
                int d1 = single(!c, a1, b1, &a2, &b2);
                int d2 = single(c, a2, b2, &a3, &b3);
                DIG[c][key] = (uint16_t)(d0 | (d1 << 3) | (d2 << 6));
                int fx, fy;
                floorPart(c, ka, kb, &fx, &fy);
                OFFX[c][key] = a3 - fx;
                OFFY[c][key] = b3 - fy;
            }
        }
    }
}

static int mod49(int x) {
    int r = x % 49;
    return r < 0 ? r + 49 : r;
}

static H3Index tripleFaceIjkToH3(const FaceIJK *fijk, int res) {
    if (res == 0) {
        if (fijk->coord.i > MAX_FACE_COORD || fijk->coord.j > MAX_FACE_COORD ||
            fijk->coord.k > MAX_FACE_COORD) {
            return H3_NULL;
        }
        H3Index h = H3_INIT;
        H3_SET_MODE(h, H3_CELL_MODE);
        H3_SET_RESOLUTION(h, 0);
        H3_SET_BASE_CELL(h, _faceIjkToBaseCell(fijk));
        return h;
    }

    int a = fijk->coord.i - fijk->coord.k;
    int b = fijk->coord.j - fijk->coord.k;
    int shift = 3 * (MAX_H3_RES - res);
    uint64_t bits = 0;
    int t = 0, rem = res;
    while (rem >= 3) {
        int c = (res - t) & 1; /* class III iff the step's resolution is odd */
        int key = mod49(a) * 49 + mod49(b);
        bits |= (uint64_t)DIG[c][key] << (3 * t);
        int fx, fy;
        floorPart(c, a, b, &fx, &fy);
        a = fx + OFFX[c][key];
        b = fy + OFFY[c][key];
        t += 3;
        rem -= 3;
    }
    while (rem > 0) {
        int c = (res - t) & 1;
        int X, Y;
        int d = single(c, a, b, &X, &Y);
        bits |= (uint64_t)d << (3 * t);
        a = X;
        b = Y;
        t++;
        rem--;
    }

    int k = 0;
    normalize3(&a, &b, &k);
    FaceIJK base = {fijk->face, {a, b, k}};
    if (a > MAX_FACE_COORD || b > MAX_FACE_COORD || k > MAX_FACE_COORD) {
        return H3_NULL;
    }
    int baseCell = _faceIjkToBaseCell(&base);

    H3Index h = H3_INIT;
    H3_SET_MODE(h, H3_CELL_MODE);
    H3_SET_RESOLUTION(h, res);
    if (_isBaseCellPentagon(baseCell)) {
        h = (bits << shift) | ((1ULL << shift) - 1);
        H3_SET_MODE(h, H3_CELL_MODE);
        H3_SET_RESOLUTION(h, res);
        H3_SET_BASE_CELL(h, baseCell);
        if (_h3LeadingNonZeroDigit(h) == K_AXES_DIGIT) {
            h = _baseCellIsCwOffset(baseCell, fijk->face) ? _h3Rotate60cw(h)
                                                          : _h3Rotate60ccw(h);
        }
        for (int r = _faceIjkToBaseCellCCWrot60(&base); r > 0; r--) {
            h = _h3RotatePent60ccw(h);
        }
        return h;
    }

    int rot = _faceIjkToBaseCellCCWrot60(&base);
    const uint64_t ones = H3_INIT / 7;
    if (rot & 1) {
        uint64_t nz = (bits | (bits >> 1) | (bits >> 2)) & ones;
        bits ^= 7 * nz;
    }
    switch (rot % 3) {
        case 1:
            bits = ((bits & (3 * ones)) << 1) | ((bits >> 2) & ones);
            break;
        case 2:
            bits = ((bits & ones) << 2) | ((bits >> 1) & (3 * ones));
            break;
    }
    h = (bits << shift) | ((1ULL << shift) - 1);
    H3_SET_MODE(h, H3_CELL_MODE);
    H3_SET_RESOLUTION(h, res);
    H3_SET_BASE_CELL(h, baseCell);
    return h;
}

static double urand(void) { return rand() / (double)RAND_MAX; }

int main(void) {
    buildTables();
    srand(20261217u);
    long n = 0, mism = 0, perRes[16] = {0}, mismRes[16] = {0};
    const long CELLS_PER_RES = 200000;
    for (int res = 0; res <= 15; res++) {
        for (long s = 0; s < CELLS_PER_RES; s++) {
            LatLng ll;
            setGeoDegs(&ll, urand() * 170.0 - 85.0, urand() * 360.0 - 180.0);
            H3Index cell;
            H3_EXPORT(latLngToCell)(&ll, res, &cell);
            FaceIJK f;
            _h3ToFaceIjk(cell, &f);
            H3Index ref = refFaceIjkToH3(&f, res);
            H3Index cand = tripleFaceIjkToH3(&f, res);
            n++;
            perRes[res]++;
            if (ref != cand) {
                mism++;
                mismRes[res]++;
                if (mism <= 5) {
                    printf("mismatch res=%d ref=%llx cand=%llx\n", res,
                           (unsigned long long)ref, (unsigned long long)cand);
                }
            }
        }
    }
    for (int res = 0; res <= 15; res++) {
        printf("res %2d: cells=%ld mismatches=%ld\n", res, perRes[res], mismRes[res]);
    }
    printf("triple_exact: cells=%ld mismatches=%ld\n", n, mism);
    return mism == 0 ? 0 : 1;
}
