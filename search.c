/* Numerical search for the last section of the paper "Perimeter and area of unions of regular polygons: two conjectures of
   Kiss and Vidnyanszky". Ordinary floating point numbers; the results are evidence, not proofs.

   cc -O2 -o search search.c -lm
   ./search optimize n k runs seed
       Starts from random centers and rotations of k regular n-gons with side 1 and changes them step by step as long as the
       perimeter-to-area ratio of the union grows. Counts the runs that end with a larger ratio than that of one n-gon.
   ./search scales n k samples seed
       Takes random rotations and random centers c_1, ..., c_k and computes Phi = r * perimeter - 2 * area for the unions
       with the centers s * c_1, ..., s * c_k for 600 values of s from large to small. For small s the number Phi / s^2 is
       -2 Q(c). Counts the samples in which Phi / s^2 is larger than max(0, -2 Q(c)) for some s.

   Phi is positive if and only if the ratio is larger than 2/r, the ratio of one n-gon with side 1 and inradius r. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_K 10
#define MAX_N 20

static const double PI = 3.14159265358979323846;
static int n, k;
static double inradius;
static uint64_t state[2];

static uint64_t next(void) {
    uint64_t a = state[0], b = state[1];
    state[0] = b;
    a ^= a << 23;
    state[1] = a ^ b ^ (a >> 17) ^ (b >> 26);
    return state[1] + b;
}
static double uniform(void) { return (double)(next() >> 11) / 9007199254740992.0; }
static double gauss(void) {
    double u = uniform(), v = uniform();
    return sqrt(-2 * log(u + 1e-300)) * cos(2 * PI * v);
}

/* Phi of the union; polygon i has the center (x[i], y[i]) and a corner in the direction angle[i].
   From every side the parts inside the other polygons are taken away. A free part of length l on a side of polygon i with
   the outer normal v contributes l * r to r * perimeter and l * (r + <c_i, v>) to 2 * area. */
static double phi(const double *x, const double *y, const double *angle, double *perimeter, double *twice_area) {
    static double nx[MAX_K][MAX_N], ny[MAX_K][MAX_N], h[MAX_K][MAX_N];
    double length = 0, area = 0, result = 0;
    for (int i = 0; i < k; i++)
        for (int a = 0; a < n; a++) {
            nx[i][a] = cos(angle[i] + (2 * a + 1) * PI / n);
            ny[i][a] = sin(angle[i] + (2 * a + 1) * PI / n);
            h[i][a] = inradius + x[i] * nx[i][a] + y[i] * ny[i][a];
        }
    for (int i = 0; i < k; i++)
        for (int a = 0; a < n; a++) {
            double px = x[i] + inradius * nx[i][a] + 0.5 * ny[i][a], py = y[i] + inradius * ny[i][a] - 0.5 * nx[i][a];
            double dx = -ny[i][a], dy = nx[i][a], from[MAX_K], to[MAX_K];
            int parts = 0;
            for (int j = 0; j < k; j++) {
                double low = 0, high = 1;
                if (j == i) continue;
                for (int b = 0; b < n && low < high; b++) {
                    double room = h[j][b] - px * nx[j][b] - py * ny[j][b], slope = dx * nx[j][b] + dy * ny[j][b];
                    if (slope > 0) { if (room / slope < high) high = room / slope; }
                    else if (slope < 0) { if (room / slope > low) low = room / slope; }
                    else if (room < 0) high = low;
                }
                if (low < high) {
                    int m = parts++;
                    for (; m > 0 && from[m - 1] > low; m--) { from[m] = from[m - 1]; to[m] = to[m - 1]; }
                    from[m] = low;
                    to[m] = high;
                }
            }
            double left = 1, end = 0;
            for (int m = 0; m < parts; m++) {
                double low = from[m] > end ? from[m] : end;
                if (to[m] > low) { left -= to[m] - low; end = to[m]; }
            }
            length += left;
            area += left * h[i][a];
            result += left * (inradius - h[i][a]);
        }
    if (perimeter) *perimeter = length;
    if (twice_area) *twice_area = area;
    return result;
}

static double gain(const double *p) {                 /* ratio of the union divided by the ratio of one n-gon, minus 1 */
    double twice_area, value = phi(p, p + MAX_K, p + 2 * MAX_K, 0, &twice_area);
    return value / twice_area;
}

static void optimize(long runs) {
    double best = -1, best_p[3 * MAX_K] = {0};
    long larger = 0;
    for (long run = 0; run < runs; run++) {
        double p[3 * MAX_K] = {0}, q[3 * MAX_K], spread = inradius * pow(60, uniform() - 1) * 1.2, step = 0.3;
        for (int i = 1; i < k; i++) {                 /* polygon 0 stays at the origin */
            p[i] = spread * gauss();
            p[MAX_K + i] = spread * gauss();
            p[2 * MAX_K + i] = 2 * PI / n * uniform();
        }
        double value = gain(p);
        for (int m = 0; m < 6000 && step > 1e-9; m++) {
            memcpy(q, p, sizeof p);
            for (int i = 1; i < k; i++) {
                q[i] += step * spread * gauss() * (next() & 1 ? 1 : 0.1);
                q[MAX_K + i] += step * spread * gauss() * (next() & 1 ? 1 : 0.1);
                q[2 * MAX_K + i] += step * 2 * PI / n * gauss() * (next() & 1 ? 1 : 0.1);
            }
            double other = gain(q);
            if (other > value) { value = other; memcpy(p, q, sizeof p); step *= 1.5; }
            else step *= 0.92;
            if (step < 1e-7 && m < 3000 && uniform() < 0.3) step = 0.05;
        }
        if (value > 1e-10) larger++;
        if (value > best) { best = value; memcpy(best_p, p, sizeof p); }
    }
    printf("optimize n=%d k=%d: %ld of %ld runs end with a larger ratio", n, k, larger, runs);
    if (larger) {
        printf(", best ratio %.6f (one n-gon has %.6f) for", (1 + best) * 2 / inradius, 2 / inradius);
        for (int i = 0; i < k; i++) printf(" (%.6f, %.6f, %.6f)", best_p[i], best_p[MAX_K + i], best_p[2 * MAX_K + i]);
    }
    printf("\n");
}

static void scales(long samples) {
    enum { STEPS = 600 };
    long above = 0, negative = 0;
    for (long sample = 0; sample < samples; sample++) {
        double x[MAX_K], y[MAX_K], angle[MAX_K], u[MAX_K], v[MAX_K], mx = 0, my = 0, size = 0, top = -1e300, last = 0;
        int close = uniform() < 0.2;                  /* sometimes nearly equal rotations */
        for (int i = 0; i < k; i++) {
            double weight = uniform() < 0.3 ? 0.1 : 1;
            angle[i] = close && i > 1 ? angle[(int)(uniform() * i)] + 1e-2 * gauss() : 2 * PI / n * uniform();
            x[i] = weight * gauss();
            y[i] = weight * gauss();
            mx += x[i] / k;
            my += y[i] / k;
        }
        for (int i = 0; i < k; i++) size += (x[i] - mx) * (x[i] - mx) + (y[i] - my) * (y[i] - my);
        size = sqrt(size);
        for (int m = 0; m < STEPS; m++) {
            double s = 20 * inradius * exp(-m * log(4000.0) / (STEPS - 1));
            for (int i = 0; i < k; i++) { u[i] = s * (x[i] - mx) / size; v[i] = s * (y[i] - my) / size; }
            last = phi(u, v, angle, 0, 0) / (s * s);
            if (last > top) top = last;
        }
        if (last > 1e-7) negative++;
        if (top > (last > 0 ? last : 0) + 1e-7) above++;
    }
    printf("scales n=%d k=%d: %ld samples, Q(c) < 0 in %ld, Phi/s^2 above max(0, -2 Q(c)) in %ld\n", n, k, samples, negative, above);
}

int main(int count, char **words) {
    if (count != 6) { fprintf(stderr, "usage: search optimize|scales n k number seed\n"); return 2; }
    n = atoi(words[2]);
    k = atoi(words[3]);
    if (n < 3 || n > MAX_N || k < 2 || k > MAX_K) return 2;
    uint64_t seed = strtoull(words[5], 0, 10);
    state[0] = seed * 0x9E3779B97F4A7C15ull + 1;
    state[1] = seed * 0xD1B54A32D192ED03ull + 7;
    for (int i = 0; i < 20; i++) next();
    inradius = 0.5 / tan(PI / n);
    if (!strcmp(words[1], "optimize")) optimize(atol(words[4]));
    else scales(atol(words[4]));
    return 0;
}
