
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <quadmath.h>

int main(void) {
    __float128 l1 = (-7.0Q + sqrtq(97.0Q)) * 0.5Q;
    __float128 inv_sqrt3 = 1.0Q / sqrtq(3.0Q);
    long long NMAX = 10000000LL;

    __float128 min_d = 1e100Q;
    __float128 min_Nd = 1e100Q;
    __float128 min_N2d = 1e100Q;
    __float128 min_N3d = 1e100Q;

    printf("# Record-breaking near-resonances for |Delta(N,a)| = |N*l1 - r_+(a)|, even a>=4, N<=%lld\n", NMAX);
    printf("%-10s %-10s %-16s %-14s %-14s %-14s %-14s\n", "N", "a", "|Delta|", "N*|Delta|", "N^2*|Delta|", "N^3*|Delta|", "|M(N,a)|");

    for (long long N = 2; N <= NMAX; N++) {
        __float128 x = (__float128)N * l1;
        // r_+(a) = (-7 + sqrt(12*(a+1)^2 - 11)) / 2 = x  =>  12*(a+1)^2 = (2x+7)^2 + 11
        __float128 y = 2.0Q * x + 7.0Q;
        __float128 a_est = sqrtq((y * y + 11.0Q) / 12.0Q) - 1.0Q;
        long long a0 = (long long)(a_est + 0.5Q);
        // Make even >= 4
        long long a_even = (a0 & ~1LL);
        if (a_even < 4) a_even = 4;

        __float128 best_d = 1e100Q;
        long long best_a = a_even;
        for (long long a = a_even - 2; a <= a_even + 4; a += 2) {
            if (a < 4) continue;
            __float128 A = (__float128)(a + 1);
            __float128 rp = (-7.0Q + sqrtq(12.0Q * A * A - 11.0Q)) * 0.5Q;
            __float128 d = fabsq(x - rp);
            if (d < best_d) {
                best_d = d;
                best_a = a;
            }
        }
        __float128 Nd = (__float128)N * best_d;
        __float128 N2d = Nd * (__float128)N;
        __float128 N3d = N2d * (__float128)N;

        int is_rec = 0;
        if (best_d < min_d) { min_d = best_d; is_rec |= 1; }
        if (Nd < min_Nd) { min_Nd = Nd; is_rec |= 2; }
        if (N2d < min_N2d) { min_N2d = N2d; is_rec |= 4; }
        if (N3d < min_N3d) { min_N3d = N3d; is_rec |= 8; }

        if (is_rec) {
            __float128 ca = 3.0Q * (__float128)best_a * (__float128)(best_a + 2);
            __float128 denom = (x + 3.0Q) * (x + 4.0Q) - ca;
            __float128 M = fabsq(ca / denom);
            printf("%-10lld %-10lld %-16.8e %-14.6e %-14.6e %-14.6e %-14.6e [%s%s%s%s]\n",
                N, best_a, (double)best_d, (double)Nd, (double)N2d, (double)N3d, (double)M,
                (is_rec&1)?"d":"", (is_rec&2)?"N":"", (is_rec&4)?"2":"", (is_rec&8)?"3":"");
        }
    }
    printf("\nSUMMARY N<=%lld:\n", NMAX);
    printf("min |Delta|     = %.10e\n", (double)min_d);
    printf("min N*|Delta|   = %.10e\n", (double)min_Nd);
    printf("min N^2*|Delta| = %.10e\n", (double)min_N2d);
    printf("min N^3*|Delta| = %.10e\n", (double)min_N3d);
    return 0;
}
