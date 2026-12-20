// SAM-3 S3xS3 G2 Cone: 64-digit Quad-Double (212-bit) kappa-deformed Full G2 Recursion (C99 + OpenMP)
// Compile: gcc -O3 -fno-fast-math -fno-associative-math -fopenmp g2_qd_kappa.c -o g2_qd_kappa -lm
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>

typedef struct { double x[4]; } qd;

static inline qd qd_from_d(double a) { qd r = {{a, 0.0, 0.0, 0.0}}; return r; }
static inline qd qd_zero(void) { qd r = {{0.0, 0.0, 0.0, 0.0}}; return r; }

static inline double quick_two_sum(double a, double b, double *err) {
    double s = a + b;
    *err = b - (s - a);
    return s;
}
static inline double two_sum(double a, double b, double *err) {
    double s = a + b;
    double bb = s - a;
    *err = (a - (s - bb)) + (b - bb);
    return s;
}
static inline double two_prod(double a, double b, double *err) {
    double p = a * b;
    *err = fma(a, b, -p);
    return p;
}
static inline void three_sum(double *a, double *b, double *c) {
    double t1, t2, t3;
    t1 = two_sum(*a, *b, &t2);
    *a = two_sum(*c, t1, &t3);
    *b = two_sum(t2, t3, c);
}
static inline void three_sum2(double *a, double *b, double *c) {
    double t1, t2, t3;
    t1 = two_sum(*a, *b, &t2);
    *a = two_sum(*c, t1, &t3);
    *b = t2 + t3;
}
static inline void renorm5(double *c0, double *c1, double *c2, double *c3, double c4) {
    double s0, s1, s2 = 0.0, s3 = 0.0;
    s0 = quick_two_sum(*c3, c4, &c4);
    s0 = quick_two_sum(*c2, s0, c3);
    s0 = quick_two_sum(*c1, s0, c2);
    *c0 = quick_two_sum(*c0, s0, c1);
    s0 = *c0; s1 = *c1;
    if (s1 != 0.0) {
        s1 = quick_two_sum(s1, *c2, &s2);
        if (s2 != 0.0) {
            s2 = quick_two_sum(s2, *c3, &s3);
            if (s3 != 0.0) s3 += c4; else s2 += c4;
        } else {
            s1 = quick_two_sum(s1, *c3, &s2);
            if (s2 != 0.0) s2 = quick_two_sum(s2, c4, &s3); else s1 = quick_two_sum(s1, c4, &s2);
        }
    } else {
        s0 = quick_two_sum(s0, *c2, &s1);
        if (s1 != 0.0) {
            s1 = quick_two_sum(s1, *c3, &s2);
            if (s2 != 0.0) s2 = quick_two_sum(s2, c4, &s3); else s1 = quick_two_sum(s1, c4, &s2);
        } else {
            s0 = quick_two_sum(s0, *c3, &s1);
            if (s1 != 0.0) s1 = quick_two_sum(s1, c4, &s2); else s0 = quick_two_sum(s0, c4, &s1);
        }
    }
    *c0 = s0; *c1 = s1; *c2 = s2; *c3 = s3;
}

static inline qd qd_neg(qd a) { qd r = {{-a.x[0], -a.x[1], -a.x[2], -a.x[3]}}; return r; }
static inline qd qd_add(qd a, qd b) {
    double s0, s1, s2, s3, t0, t1, t2, t3;
    s0 = two_sum(a.x[0], b.x[0], &t0);
    s1 = two_sum(a.x[1], b.x[1], &t1);
    s2 = two_sum(a.x[2], b.x[2], &t2);
    s3 = two_sum(a.x[3], b.x[3], &t3);
    s1 = two_sum(s1, t0, &t0);
    three_sum(&s2, &t0, &t1);
    three_sum2(&s3, &t0, &t2);
    t0 = t0 + t1 + t3;
    renorm5(&s0, &s1, &s2, &s3, t0);
    qd r = {{s0, s1, s2, s3}};
    return r;
}
static inline qd qd_sub(qd a, qd b) { return qd_add(a, qd_neg(b)); }
static inline qd qd_mul(qd a, qd b) {
    double p0, p1, p2, p3, p4, p5, q0, q1, q2, q3, q4, q5, t0, t1, s0, s1, s2;
    p0 = two_prod(a.x[0], b.x[0], &q0);
    p1 = two_prod(a.x[0], b.x[1], &q1);
    p2 = two_prod(a.x[1], b.x[0], &q2);
    p3 = two_prod(a.x[0], b.x[2], &q3);
    p4 = two_prod(a.x[1], b.x[1], &q4);
    p5 = two_prod(a.x[2], b.x[0], &q5);
    three_sum(&p1, &p2, &q0);
    three_sum(&p2, &q1, &q2);
    three_sum(&p3, &p4, &p5);
    s0 = two_sum(p2, p3, &t0);
    s1 = two_sum(q1, p4, &t1);
    s2 = q2 + p5;
    s1 = two_sum(s1, t0, &t0);
    s2 += (t0 + t1);
    s1 += a.x[0]*b.x[3] + a.x[1]*b.x[2] + a.x[2]*b.x[1] + a.x[3]*b.x[0] + q0 + q3 + q4 + q5;
    renorm5(&p0, &p1, &s0, &s1, s2);
    qd r = {{p0, p1, s0, s1}};
    return r;
}
static inline qd qd_div(qd a, qd b) {
    double q0, q1, q2, q3, q4;
    qd r;
    q0 = a.x[0] / b.x[0]; r = qd_sub(a, qd_mul(b, qd_from_d(q0)));
    q1 = r.x[0] / b.x[0]; r = qd_sub(r, qd_mul(b, qd_from_d(q1)));
    q2 = r.x[0] / b.x[0]; r = qd_sub(r, qd_mul(b, qd_from_d(q2)));
    q3 = r.x[0] / b.x[0]; r = qd_sub(r, qd_mul(b, qd_from_d(q3)));
    q4 = r.x[0] / b.x[0];
    renorm5(&q0, &q1, &q2, &q3, q4);
    qd out = {{q0, q1, q2, q3}};
    return out;
}
static inline int qd_lt(qd a, qd b) {
    for (int i = 0; i < 4; ++i) if (a.x[i] != b.x[i]) return a.x[i] < b.x[i];
    return 0;
}
static inline qd qd_abs(qd a) { return (a.x[0] < 0.0) ? qd_neg(a) : a; }
static inline qd qd_sqrt(qd a) {
    if (a.x[0] <= 0.0) return qd_zero();
    qd x = qd_from_d(1.0 / sqrt(a.x[0]));
    qd half = qd_from_d(0.5), one = qd_from_d(1.0);
    for (int it = 0; it < 4; ++it)
        x = qd_add(x, qd_mul(half, qd_mul(x, qd_sub(one, qd_mul(a, qd_mul(x, x))))));
    return qd_mul(a, x);
}

static qd parse_qd(const char *s) {
    int neg = 0;
    while (*s == ' ' || *s == '\t') ++s;
    if (*s == '-' || *s == '+') { neg = (*s == '-'); ++s; }
    qd val = qd_zero(), ten = qd_from_d(10.0);
    int seen_dot = 0, frac = 0;
    while (*s) {
        if (*s >= '0' && *s <= '9') {
            val = qd_add(qd_mul(val, ten), qd_from_d((double)(*s - '0')));
            if (seen_dot) ++frac;
            ++s;
        } else if (*s == '.' && !seen_dot) { seen_dot = 1; ++s; }
        else break;
    }
    int exp10 = 0;
    if (*s == 'e' || *s == 'E') { ++s; exp10 = atoi(s); }
    int tot = exp10 - frac;
    if (tot != 0) {
        qd p10 = qd_from_d(1.0), base = (tot > 0) ? ten : qd_div(qd_from_d(1.0), ten);
        int e = abs(tot);
        while (e > 0) { if (e & 1) p10 = qd_mul(p10, base); base = qd_mul(base, base); e >>= 1; }
        val = qd_mul(val, p10);
    }
    return neg ? qd_neg(val) : val;
}

static void qd_to_str(qd a, int digits, char *buf) {
    if (a.x[0] == 0.0) { strcpy(buf, "0.0"); return; }
    char *p = buf;
    if (a.x[0] < 0.0) { *p++ = '-'; a = qd_neg(a); }
    int e = (int)floor(log10(a.x[0]));
    qd ten = qd_from_d(10.0), p10 = qd_from_d(1.0);
    qd base = (e >= 0) ? qd_div(qd_from_d(1.0), ten) : ten;
    int ae = abs(e);
    while (ae > 0) { if (ae & 1) p10 = qd_mul(p10, base); base = qd_mul(base, base); ae >>= 1; }
    a = qd_mul(a, p10);
    while (a.x[0] >= 10.0) { a = qd_div(a, ten); ++e; }
    while (a.x[0] < 1.0 && a.x[0] > 0.0) { a = qd_mul(a, ten); --e; }
    for (int i = 0; i < digits; ++i) {
        int d = (int)floor(a.x[0]);
        if (d < 0) d = 0; if (d > 9) d = 9;
        *p++ = (char)('0' + d);
        if (i == 0) *p++ = '.';
        a = qd_mul(qd_sub(a, qd_from_d((double)d)), ten);
    }
    sprintf(p, "e%+03d", e);
}

static qd QD_PI;
static void qd_sincos(qd x, qd *s, qd *c) {
    qd two_pi = qd_mul(qd_from_d(2.0), QD_PI);
    double k = floor(qd_div(x, two_pi).x[0] + 0.5);
    x = qd_sub(x, qd_mul(qd_from_d(k), two_pi));
    int shifts = 0;
    while (fabs(x.x[0]) > 0.015625) { x = qd_mul(x, qd_from_d(0.5)); ++shifts; }
    qd x2 = qd_mul(x, x);
    *s = x; *c = qd_from_d(1.0);
    qd ts = x, tc = qd_from_d(1.0);
    for (int n = 1; n <= 15; ++n) {
        tc = qd_div(qd_neg(qd_mul(tc, x2)), qd_from_d((double)(2*n - 1) * (2*n)));
        *c = qd_add(*c, tc);
        ts = qd_div(qd_neg(qd_mul(ts, x2)), qd_from_d((double)(2*n) * (2*n + 1)));
        *s = qd_add(*s, ts);
        if (fabs(tc.x[0]) < 1e-66 && fabs(ts.x[0]) < 1e-66) break;
    }
    for (int i = 0; i < shifts; ++i) {
        qd ns = qd_mul(qd_from_d(2.0), qd_mul(*s, *c));
        qd nc = qd_sub(qd_mul(*c, *c), qd_mul(*s, *s));
        *s = ns; *c = nc;
    }
}

typedef struct { qd re, im; } cqd;
static inline cqd cqd_zero(void) { cqd r = {qd_zero(), qd_zero()}; return r; }
static inline cqd cqd_make(qd r, qd i) { cqd z = {r, i}; return z; }
static inline cqd cqd_add(cqd a, cqd b) { return cqd_make(qd_add(a.re, b.re), qd_add(a.im, b.im)); }
static inline cqd cqd_sub(cqd a, cqd b) { return cqd_make(qd_sub(a.re, b.re), qd_sub(a.im, b.im)); }
static inline cqd cqd_neg(cqd a) { return cqd_make(qd_neg(a.re), qd_neg(a.im)); }
static inline cqd cqd_mul(cqd a, cqd b) {
    return cqd_make(qd_sub(qd_mul(a.re, b.re), qd_mul(a.im, b.im)),
                    qd_add(qd_mul(a.re, b.im), qd_mul(a.im, b.re)));
}
static inline cqd cqd_smul(qd s, cqd a) { return cqd_make(qd_mul(s, a.re), qd_mul(s, a.im)); }
static inline cqd cqd_sdiv(cqd a, qd s) { return cqd_make(qd_div(a.re, s), qd_div(a.im, s)); }
static inline cqd cqd_conj(cqd a) { return cqd_make(a.re, qd_neg(a.im)); }
static inline qd cqd_norm2(cqd a) { return qd_add(qd_mul(a.re, a.re), qd_mul(a.im, a.im)); }
static inline qd cqd_abs(cqd a) { return qd_sqrt(cqd_norm2(a)); }

#define MAXR 24
#define MAXC 16
typedef struct { int rows, cols; cqd d[MAXR * MAXC]; } CMat;
static inline cqd *cm_at(CMat *M, int r, int c) { return &M->d[r * M->cols + c]; }
static inline cqd cm_get(const CMat *M, int r, int c) { return M->d[r * M->cols + c]; }
static void cm_init(CMat *M, int r, int c) {
    M->rows = r; M->cols = c;
    for (int i = 0; i < r * c; ++i) M->d[i] = cqd_zero();
}

// One-sided complex Jacobi SVD (m >= n)
typedef struct { int m, n; qd S[MAXC]; CMat U, V; } JacobiSVD;
static void jacobi_svd(const CMat *A, JacobiSVD *svd) {
    int m = A->rows, n = A->cols;
    svd->m = m; svd->n = n;
    svd->U = *A;
    cm_init(&svd->V, n, n);
    for (int i = 0; i < n; ++i) *cm_at(&svd->V, i, i) = cqd_make(qd_from_d(1.0), qd_zero());
    for (int sweep = 0; sweep < 45; ++sweep) {
        int converged = 1;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                qd app = qd_zero(), aqq = qd_zero();
                cqd apq = cqd_zero();
                for (int r = 0; r < m; ++r) {
                    cqd up = cm_get(&svd->U, r, p), uq = cm_get(&svd->U, r, q);
                    app = qd_add(app, cqd_norm2(up));
                    aqq = qd_add(aqq, cqd_norm2(uq));
                    apq = cqd_add(apq, cqd_mul(cqd_conj(up), uq));
                }
                qd abs_apq = cqd_abs(apq);
                qd thresh = qd_mul(qd_from_d(1e-58), qd_sqrt(qd_mul(app, aqq)));
                if (qd_lt(thresh, abs_apq) && abs_apq.x[0] > 0.0) {
                    converged = 0;
                    cqd ephi = cqd_sdiv(apq, abs_apq);
                    cqd emphi = cqd_conj(ephi);
                    qd tau = qd_div(qd_sub(aqq, app), qd_mul(qd_from_d(2.0), abs_apq));
                    qd one = qd_from_d(1.0);
                    qd sq = qd_sqrt(qd_add(one, qd_mul(tau, tau)));
                    qd t = (tau.x[0] >= 0.0) ? qd_div(one, qd_add(tau, sq)) : qd_neg(qd_div(one, qd_add(qd_neg(tau), sq)));
                    qd c = qd_div(one, qd_sqrt(qd_add(one, qd_mul(t, t))));
                    qd s = qd_mul(t, c);
                    cqd s_emphi = cqd_smul(s, emphi), s_ephi = cqd_smul(s, ephi);
                    for (int r = 0; r < m; ++r) {
                        cqd up = cm_get(&svd->U, r, p), uq = cm_get(&svd->U, r, q);
                        *cm_at(&svd->U, r, p) = cqd_sub(cqd_smul(c, up), cqd_mul(s_emphi, uq));
                        *cm_at(&svd->U, r, q) = cqd_add(cqd_mul(s_ephi, up), cqd_smul(c, uq));
                    }
                    for (int r = 0; r < n; ++r) {
                        cqd vp = cm_get(&svd->V, r, p), vq = cm_get(&svd->V, r, q);
                        *cm_at(&svd->V, r, p) = cqd_sub(cqd_smul(c, vp), cqd_mul(s_emphi, vq));
                        *cm_at(&svd->V, r, q) = cqd_add(cqd_mul(s_ephi, vp), cqd_smul(c, vq));
                    }
                }
            }
        }
        if (converged) break;
    }
    for (int j = 0; j < n; ++j) {
        qd n2 = qd_zero();
        for (int r = 0; r < m; ++r) n2 = qd_add(n2, cqd_norm2(cm_get(&svd->U, r, j)));
        svd->S[j] = qd_sqrt(n2);
        if (svd->S[j].x[0] > 0.0)
            for (int r = 0; r < m; ++r) *cm_at(&svd->U, r, j) = cqd_sdiv(cm_get(&svd->U, r, j), svd->S[j]);
    }
    // Sort descending
    int ord[MAXC];
    for (int i = 0; i < n; ++i) ord[i] = i;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (qd_lt(svd->S[ord[i]], svd->S[ord[j]])) { int tmp = ord[i]; ord[i] = ord[j]; ord[j] = tmp; }
    qd S2[MAXC]; CMat U2, V2;
    cm_init(&U2, m, n); cm_init(&V2, n, n);
    for (int j = 0; j < n; ++j) {
        S2[j] = svd->S[ord[j]];
        for (int r = 0; r < m; ++r) *cm_at(&U2, r, j) = cm_get(&svd->U, r, ord[j]);
        for (int r = 0; r < n; ++r) *cm_at(&V2, r, j) = cm_get(&svd->V, r, ord[j]);
    }
    for (int j = 0; j < n; ++j) svd->S[j] = S2[j];
    svd->U = U2; svd->V = V2;
}

typedef struct { int a, b, c, i, j; qd val; } BEntry;
typedef struct { int sa, i, j, k, sgn; } F3Entry;

typedef struct {
    qd PHI0[35];
    int SUB3[19];
    int nF3; F3Entry *F3;
    int nB;  BEntry *B_sparse;
    int I3[35][6][3], SG3[35][6];
    CMat Tp_REF, Tp_0;
    CMat D0[5], D1[5], D2[5], d0[5];
    cqd B3_REF[13][35][3], B4_REF[13][35][3], B3_0[5][35][1], B4_0[5][35][1];
    cqd x1[13];
} Geom;

static void read_cmat(FILE *f, CMat *M) {
    int r, c;
    if (fscanf(f, "%d %d", &r, &c) != 2) exit(1);
    cm_init(M, r, c);
    char sr[128], si[128];
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < c; ++j) {
            if (fscanf(f, "%127s %127s", sr, si) != 2) exit(1);
            *cm_at(M, i, j) = cqd_make(parse_qd(sr), parse_qd(si));
        }
}

static void load_geom(const char *path, Geom *G) {
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    char tag[64], s1[128], s2[128]; int n;
    fscanf(f, "%63s %d", tag, &n);
    for (int i = 0; i < 35; ++i) { fscanf(f, "%127s", s1); G->PHI0[i] = parse_qd(s1); }
    fscanf(f, "%63s %d", tag, &n);
    for (int i = 0; i < 19; ++i) fscanf(f, "%d", &G->SUB3[i]);
    fscanf(f, "%63s %d", tag, &n); G->nF3 = n; G->F3 = malloc(n * sizeof(F3Entry));
    for (int q = 0; q < n; ++q) fscanf(f, "%d %d %d %d %d", &G->F3[q].sa, &G->F3[q].i, &G->F3[q].j, &G->F3[q].k, &G->F3[q].sgn);
    fscanf(f, "%63s %d", tag, &n); G->nB = n; G->B_sparse = malloc(n * sizeof(BEntry));
    qd inv144 = qd_div(qd_from_d(1.0), qd_from_d(144.0));
    for (int q = 0; q < n; ++q) {
        int iv;
        fscanf(f, "%d %d %d %d %d %d", &G->B_sparse[q].a, &G->B_sparse[q].b, &G->B_sparse[q].c, &G->B_sparse[q].i, &G->B_sparse[q].j, &iv);
        G->B_sparse[q].val = qd_mul(qd_from_d((double)iv), inv144);
    }
    fscanf(f, "%63s %d", tag, &n);
    for (int qi = 0; qi < 35; ++qi)
        for (int oi = 0; oi < 6; ++oi)
            fscanf(f, "%d %d %d %d", &G->I3[qi][oi][0], &G->I3[qi][oi][1], &G->I3[qi][oi][2], &G->SG3[qi][oi]);
    fscanf(f, "%63s", tag); read_cmat(f, &G->Tp_REF);
    fscanf(f, "%63s", tag); read_cmat(f, &G->Tp_0);
    for (int k = 0; k < 5; ++k) { fscanf(f, "%63s", tag); read_cmat(f, &G->D0[k]); }
    for (int k = 0; k < 5; ++k) { fscanf(f, "%63s", tag); read_cmat(f, &G->D1[k]); }
    for (int k = 0; k < 5; ++k) { fscanf(f, "%63s", tag); read_cmat(f, &G->D2[k]); }
    for (int k = 0; k < 5; ++k) { fscanf(f, "%63s", tag); read_cmat(f, &G->d0[k]); }
    // B3_REF (13 x 35 x 3), B4_REF (13 x 35 x 3), B3_0 (5 x 35 x 1), B4_0 (5 x 35 x 1)
    fscanf(f, "%63s %d", tag, &n);
    for (int i = 0; i < 13; ++i) {
        int r, c; fscanf(f, "%d %d", &r, &c);
        for (int rr = 0; rr < 35; ++rr) for (int cc = 0; cc < 3; ++cc) {
            fscanf(f, "%127s %127s", s1, s2); G->B3_REF[i][rr][cc] = cqd_make(parse_qd(s1), parse_qd(s2));
        }
    }
    fscanf(f, "%63s %d", tag, &n);
    for (int i = 0; i < 13; ++i) {
        int r, c; fscanf(f, "%d %d", &r, &c);
        for (int rr = 0; rr < 35; ++rr) for (int cc = 0; cc < 3; ++cc) {
            fscanf(f, "%127s %127s", s1, s2); G->B4_REF[i][rr][cc] = cqd_make(parse_qd(s1), parse_qd(s2));
        }
    }
    fscanf(f, "%63s %d", tag, &n);
    for (int i = 0; i < 5; ++i) {
        int r, c; fscanf(f, "%d %d", &r, &c);
        for (int rr = 0; rr < 35; ++rr) {
            fscanf(f, "%127s %127s", s1, s2); G->B3_0[i][rr][0] = cqd_make(parse_qd(s1), parse_qd(s2));
        }
    }
    fscanf(f, "%63s %d", tag, &n);
    for (int i = 0; i < 5; ++i) {
        int r, c; fscanf(f, "%d %d", &r, &c);
        for (int rr = 0; rr < 35; ++rr) {
            fscanf(f, "%127s %127s", s1, s2); G->B4_0[i][rr][0] = cqd_make(parse_qd(s1), parse_qd(s2));
        }
    }
    fscanf(f, "%63s %d", tag, &n);
    for (int i = 0; i < 13; ++i) {
        fscanf(f, "%127s %127s", s1, s2); G->x1[i] = cqd_make(parse_qd(s1), parse_qd(s2));
    }
    fclose(f);
}

static CMat d_cone(const CMat d[5], int k, qd lam, int n_prev, int n_curr) {
    const CMat *dk = &d[k];
    int n_next = dk->rows;
    CMat M; cm_init(&M, n_curr + n_next, n_prev + n_curr);
    if (k >= 1) {
        const CMat *dkm1 = &d[k - 1];
        for (int r = 0; r < n_curr; ++r)
            for (int c = 0; c < n_prev; ++c) *cm_at(&M, r, c) = cqd_neg(cm_get(dkm1, r, c));
    }
    qd lamk = qd_add(lam, qd_from_d((double)k));
    for (int r = 0; r < n_curr; ++r) *cm_at(&M, r, n_prev + r) = cqd_make(lamk, qd_zero());
    for (int r = 0; r < n_next; ++r)
        for (int c = 0; c < n_curr; ++c) *cm_at(&M, n_curr + r, n_prev + c) = cm_get(dk, r, c);
    return M;
}

static CMat matmul(const CMat *A, const CMat *B) {
    CMat C; cm_init(&C, A->rows, B->cols);
    for (int i = 0; i < A->rows; ++i)
        for (int k = 0; k < A->cols; ++k) {
            cqd a = cm_get(A, i, k);
            if (a.re.x[0] == 0.0 && a.im.x[0] == 0.0) continue;
            for (int j = 0; j < B->cols; ++j)
                *cm_at(&C, i, j) = cqd_add(cm_get(&C, i, j), cqd_mul(a, cm_get(B, k, j)));
        }
    return C;
}

static void inv7x7(const qd A_in[49], qd A_out[49]) {
    qd A[7][14];
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) {
            A[i][j] = A_in[i * 7 + j];
            A[i][7 + j] = (i == j) ? qd_from_d(1.0) : qd_zero();
        }
    for (int col = 0; col < 7; ++col) {
        int piv = col; double mx = fabs(A[col][col].x[0]);
        for (int r = col + 1; r < 7; ++r) {
            double v = fabs(A[r][col].x[0]);
            if (v > mx) { mx = v; piv = r; }
        }
        if (piv != col) for (int j = 0; j < 14; ++j) { qd t = A[col][j]; A[col][j] = A[piv][j]; A[piv][j] = t; }
        qd invp = qd_div(qd_from_d(1.0), A[col][col]);
        for (int j = 0; j < 14; ++j) A[col][j] = qd_mul(A[col][j], invp);
        for (int r = 0; r < 7; ++r) {
            if (r == col) continue;
            qd f = A[r][col]; if (f.x[0] == 0.0) continue;
            for (int j = col; j < 14; ++j) A[r][j] = qd_sub(A[r][j], qd_mul(f, A[col][j]));
        }
    }
    for (int i = 0; i < 7; ++i) for (int j = 0; j < 7; ++j) A_out[i * 7 + j] = A[i][7 + j];
}

static int PAIR21[7][7], PAIR21_SGN[7][7], PAIR21_B[21], PAIR21_C[21];
static int TRIP35[7][7][7], TRIP35_SGN[7][7][7], TRIP35_I[35], TRIP35_J[35], TRIP35_K[35];

static void init_indices(void) {
    int p = 0;
    for (int b = 0; b < 7; ++b) for (int c = 0; c < 7; ++c) { PAIR21[b][c] = -1; PAIR21_SGN[b][c] = 0; }
    for (int b = 0; b < 7; ++b) for (int c = b + 1; c < 7; ++c) {
        PAIR21[b][c] = p; PAIR21_SGN[b][c] = 1;
        PAIR21[c][b] = p; PAIR21_SGN[c][b] = -1;
        PAIR21_B[p] = b; PAIR21_C[p] = c; ++p;
    }
    int t = 0;
    for (int i = 0; i < 7; ++i) for (int j = 0; j < 7; ++j) for (int k = 0; k < 7; ++k) {
        TRIP35[i][j][k] = -1; TRIP35_SGN[i][j][k] = 0;
    }
    for (int i = 0; i < 7; ++i) for (int j = i + 1; j < 7; ++j) for (int k = j + 1; k < 7; ++k) {
        TRIP35_I[t] = i; TRIP35_J[t] = j; TRIP35_K[t] = k;
        int perms[6][4] = {{i,j,k,1},{j,k,i,1},{k,i,j,1},{j,i,k,-1},{i,k,j,-1},{k,j,i,-1}};
        for (int q = 0; q < 6; ++q) {
            TRIP35[perms[q][0]][perms[q][1]][perms[q][2]] = t;
            TRIP35_SGN[perms[q][0]][perms[q][1]][perms[q][2]] = perms[q][3];
        }
        ++t;
    }
}

typedef struct {
    int cap;
    qd (*V)[19];
    qd (*UV)[361];
    qd (*P35)[35];
    qd (*Bk)[49];
    qd (*Bi)[49];
    qd *Lg;
    qd *s;
    qd (*X)[147];
    qd (*Y)[343];
    qd (*Cn)[35];
    qd last_BN_src[49];
    qd last_uvN_src[361];
    qd B0i[49];
} NodeSeries;

static void epsc35(const Geom *G, const qd Z35[35], qd out[35]) {
    for (int qi = 0; qi < 35; ++qi) {
        int o0 = G->I3[qi][0][0], o1 = G->I3[qi][0][1], o2 = G->I3[qi][0][2];
        int ti = TRIP35[o0][o1][o2];
        int sg = G->SG3[qi][0] * TRIP35_SGN[o0][o1][o2];
        out[qi] = (sg > 0) ? Z35[ti] : qd_neg(Z35[ti]);
    }
}

static void ns_init(NodeSeries *ns, int maxN, const Geom *G) {
    ns->cap = maxN + 2;
    ns->V   = calloc(ns->cap, sizeof(*ns->V));
    ns->UV  = calloc(ns->cap, sizeof(*ns->UV));
    ns->P35 = calloc(ns->cap, sizeof(*ns->P35));
    ns->Bk  = calloc(ns->cap, sizeof(*ns->Bk));
    ns->Bi  = calloc(ns->cap, sizeof(*ns->Bi));
    ns->Lg  = calloc(ns->cap, sizeof(qd));
    ns->s   = calloc(ns->cap, sizeof(qd));
    ns->X   = calloc(ns->cap, sizeof(*ns->X));
    ns->Y   = calloc(ns->cap, sizeof(*ns->Y));
    ns->Cn  = calloc(ns->cap, sizeof(*ns->Cn));

    for (int a = 0; a < 19; ++a) ns->V[0][a] = G->PHI0[G->SUB3[a]];
    for (int a = 0; a < 19; ++a) for (int b = 0; b < 19; ++b)
        ns->UV[0][a * 19 + b] = qd_mul(ns->V[0][a], ns->V[0][b]);
    for (int q = 0; q < G->nF3; ++q) {
        const F3Entry *e = &G->F3[q];
        if (e->i < e->j && e->j < e->k) {
            int ti = TRIP35[e->i][e->j][e->k];
            ns->P35[0][ti] = qd_add(ns->P35[0][ti], e->sgn > 0 ? ns->V[0][e->sa] : qd_neg(ns->V[0][e->sa]));
        }
    }
    for (int q = 0; q < G->nB; ++q) {
        const BEntry *e = &G->B_sparse[q];
        ns->Bk[0][e->i * 7 + e->j] = qd_add(ns->Bk[0][e->i * 7 + e->j],
            qd_mul(qd_mul(ns->UV[0][e->a * 19 + e->b], ns->V[0][e->c]), e->val));
    }
    inv7x7(ns->Bk[0], ns->B0i);
    memcpy(ns->Bi[0], ns->B0i, 49 * sizeof(qd));
    ns->Lg[0] = qd_zero();
    ns->s[0]  = qd_from_d(1.0);

    for (int i = 0; i < 7; ++i)
        for (int p = 0; p < 21; ++p) {
            int b = PAIR21_B[p], c = PAIR21_C[p];
            qd acc = qd_zero();
            for (int a = 0; a < 7; ++a) {
                int ti = TRIP35[a][b][c];
                if (ti >= 0) acc = qd_add(acc, qd_mul(ns->B0i[i * 7 + a], TRIP35_SGN[a][b][c] > 0 ? ns->P35[0][ti] : qd_neg(ns->P35[0][ti])));
            }
            ns->X[0][i * 21 + p] = acc;
        }
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j)
            for (int c = 0; c < 7; ++c) {
                qd acc = qd_zero();
                for (int b = 0; b < 7; ++b) {
                    int p = PAIR21[b][c];
                    if (p >= 0) {
                        qd xv = ns->X[0][i * 21 + p];
                        acc = qd_add(acc, qd_mul(ns->B0i[j * 7 + b], PAIR21_SGN[b][c] > 0 ? xv : qd_neg(xv)));
                    }
                }
                ns->Y[0][(i * 7 + j) * 7 + c] = acc;
            }
    qd z0[35];
    for (int ti = 0; ti < 35; ++ti) {
        int i = TRIP35_I[ti], j = TRIP35_J[ti], k = TRIP35_K[ti];
        qd acc = qd_zero();
        for (int c = 0; c < 7; ++c) acc = qd_add(acc, qd_mul(ns->B0i[k * 7 + c], ns->Y[0][(i * 7 + j) * 7 + c]));
        z0[ti] = acc;
    }
    epsc35(G, z0, ns->Cn[0]);
}

static void ns_free(NodeSeries *ns) {
    free(ns->V); free(ns->UV); free(ns->P35); free(ns->Bk); free(ns->Bi);
    free(ns->Lg); free(ns->s); free(ns->X); free(ns->Y); free(ns->Cn);
}

static void ns_preview_SN(NodeSeries *ns, int N, const Geom *G, qd SN_out[35]) {
    qd uvN_src[361]; memset(uvN_src, 0, sizeof(uvN_src));
    for (int i = 1; i < N; ++i)
        for (int a = 0; a < 19; ++a)
            for (int b = 0; b < 19; ++b)
                uvN_src[a * 19 + b] = qd_add(uvN_src[a * 19 + b], qd_mul(ns->V[i][a], ns->V[N - i][b]));
    qd BN_src[49]; memset(BN_src, 0, sizeof(BN_src));
    for (int q = 0; q < G->nB; ++q) {
        const BEntry *e = &G->B_sparse[q];
        qd acc = qd_mul(uvN_src[e->a * 19 + e->b], ns->V[0][e->c]);
        for (int k = 1; k < N; ++k)
            acc = qd_add(acc, qd_mul(ns->UV[N - k][e->a * 19 + e->b], ns->V[k][e->c]));
        BN_src[e->i * 7 + e->j] = qd_add(BN_src[e->i * 7 + e->j], qd_mul(acc, e->val));
    }
    memcpy(ns->last_uvN_src, uvN_src, sizeof(uvN_src));
    memcpy(ns->last_BN_src, BN_src, sizeof(BN_src));

    qd Bi_sum[49];
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) {
            qd acc = qd_zero();
            for (int m = 0; m < 7; ++m) {
                acc = qd_add(acc, qd_mul(BN_src[i * 7 + m], ns->Bi[0][m * 7 + j]));
                for (int k = 1; k < N; ++k)
                    acc = qd_add(acc, qd_mul(ns->Bk[k][i * 7 + m], ns->Bi[N - k][m * 7 + j]));
            }
            Bi_sum[i * 7 + j] = acc;
        }
    qd BiN_src[49];
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) {
            qd acc = qd_zero();
            for (int m = 0; m < 7; ++m) acc = qd_add(acc, qd_mul(ns->B0i[i * 7 + m], Bi_sum[m * 7 + j]));
            BiN_src[i * 7 + j] = qd_neg(acc);
        }
    qd LgN_src = qd_zero(), qN = qd_from_d((double)N);
    for (int i = 0; i < 7; ++i)
        for (int m = 0; m < 7; ++m) {
            LgN_src = qd_add(LgN_src, qd_mul(qN, qd_mul(ns->Bi[0][i * 7 + m], BN_src[m * 7 + i])));
            for (int k = 1; k < N; ++k)
                LgN_src = qd_add(LgN_src, qd_mul(qd_from_d((double)k), qd_mul(ns->Bi[N - k][i * 7 + m], ns->Bk[k][m * 7 + i])));
        }
    LgN_src = qd_div(LgN_src, qN);
    qd alpha = qd_div(qd_from_d(4.0), qd_from_d(9.0));
    qd sN_src = qd_mul(qN, qd_mul(alpha, qd_mul(LgN_src, ns->s[0])));
    for (int k = 1; k < N; ++k)
        sN_src = qd_add(sN_src, qd_mul(qd_from_d((double)k), qd_mul(alpha, qd_mul(ns->Lg[k], ns->s[N - k]))));
    sN_src = qd_div(sN_src, qN);

    qd XN_src[147];
    for (int i = 0; i < 7; ++i)
        for (int p = 0; p < 21; ++p) {
            int b = PAIR21_B[p], c = PAIR21_C[p];
            qd acc = qd_zero();
            for (int a = 0; a < 7; ++a) {
                int ti = TRIP35[a][b][c]; if (ti < 0) continue;
                int sg = TRIP35_SGN[a][b][c];
                qd ta = qd_mul(BiN_src[i * 7 + a], ns->P35[0][ti]);
                for (int r = 1; r < N; ++r) ta = qd_add(ta, qd_mul(ns->Bi[r][i * 7 + a], ns->P35[N - r][ti]));
                acc = qd_add(acc, sg > 0 ? ta : qd_neg(ta));
            }
            XN_src[i * 21 + p] = acc;
        }
    qd YN_src[343];
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j)
            for (int c = 0; c < 7; ++c) {
                qd acc = qd_zero();
                for (int b = 0; b < 7; ++b) {
                    int p = PAIR21[b][c]; if (p < 0) continue;
                    int sg = PAIR21_SGN[b][c];
                    qd ta = qd_add(qd_mul(ns->Bi[0][j * 7 + b], XN_src[i * 21 + p]),
                                   qd_mul(BiN_src[j * 7 + b], ns->X[0][i * 21 + p]));
                    for (int r = 1; r < N; ++r) ta = qd_add(ta, qd_mul(ns->Bi[r][j * 7 + b], ns->X[N - r][i * 21 + p]));
                    acc = qd_add(acc, sg > 0 ? ta : qd_neg(ta));
                }
                YN_src[(i * 7 + j) * 7 + c] = acc;
            }
    qd ZN_src[35], CnN_src[35];
    for (int ti = 0; ti < 35; ++ti) {
        int i = TRIP35_I[ti], j = TRIP35_J[ti], k = TRIP35_K[ti];
        qd acc = qd_zero();
        for (int c = 0; c < 7; ++c) {
            int ij = (i * 7 + j) * 7 + c;
            acc = qd_add(acc, qd_add(qd_mul(ns->Bi[0][k * 7 + c], YN_src[ij]), qd_mul(BiN_src[k * 7 + c], ns->Y[0][ij])));
            for (int r = 1; r < N; ++r) acc = qd_add(acc, qd_mul(ns->Bi[r][k * 7 + c], ns->Y[N - r][ij]));
        }
        ZN_src[ti] = acc;
    }
    epsc35(G, ZN_src, CnN_src);
    for (int qi = 0; qi < 35; ++qi) {
        qd acc = qd_add(qd_mul(ns->s[0], CnN_src[qi]), qd_mul(sN_src, ns->Cn[0][qi]));
        for (int p = 1; p < N; ++p) acc = qd_add(acc, qd_mul(ns->s[p], ns->Cn[N - p][qi]));
        SN_out[qi] = acc;
    }
}

static void ns_commit_eta(NodeSeries *ns, int N, const Geom *G, const qd eta_real[35]) {
    for (int a = 0; a < 19; ++a) ns->V[N][a] = eta_real[G->SUB3[a]];
    for (int a = 0; a < 19; ++a)
        for (int b = 0; b < 19; ++b) {
            qd base = (N >= 2) ? ns->last_uvN_src[a * 19 + b] : qd_zero();
            ns->UV[N][a * 19 + b] = qd_add(base, qd_add(qd_mul(ns->V[0][a], ns->V[N][b]), qd_mul(ns->V[N][a], ns->V[0][b])));
        }
    for (int q = 0; q < G->nF3; ++q) {
        const F3Entry *e = &G->F3[q];
        if (e->i < e->j && e->j < e->k) {
            int ti = TRIP35[e->i][e->j][e->k];
            ns->P35[N][ti] = qd_add(ns->P35[N][ti], e->sgn > 0 ? ns->V[N][e->sa] : qd_neg(ns->V[N][e->sa]));
        }
    }
    if (N >= 2) memcpy(ns->Bk[N], ns->last_BN_src, 49 * sizeof(qd));
    else memset(ns->Bk[N], 0, 49 * sizeof(qd));
    for (int q = 0; q < G->nB; ++q) {
        const BEntry *e = &G->B_sparse[q];
        qd t1 = qd_mul(qd_add(qd_mul(ns->V[0][e->a], ns->V[N][e->b]), qd_mul(ns->V[N][e->a], ns->V[0][e->b])), ns->V[0][e->c]);
        qd t2 = qd_mul(ns->UV[0][e->a * 19 + e->b], ns->V[N][e->c]);
        ns->Bk[N][e->i * 7 + e->j] = qd_add(ns->Bk[N][e->i * 7 + e->j], qd_mul(qd_add(t1, t2), e->val));
    }
    qd Bi_sum[49];
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) {
            qd acc = qd_zero();
            for (int m = 0; m < 7; ++m)
                for (int k = 1; k <= N; ++k)
                    acc = qd_add(acc, qd_mul(ns->Bk[k][i * 7 + m], ns->Bi[N - k][m * 7 + j]));
            Bi_sum[i * 7 + j] = acc;
        }
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) {
            qd acc = qd_zero();
            for (int m = 0; m < 7; ++m) acc = qd_add(acc, qd_mul(ns->B0i[i * 7 + m], Bi_sum[m * 7 + j]));
            ns->Bi[N][i * 7 + j] = qd_neg(acc);
        }
    qd LgN = qd_zero(), qN = qd_from_d((double)N);
    for (int i = 0; i < 7; ++i)
        for (int m = 0; m < 7; ++m)
            for (int k = 1; k <= N; ++k)
                LgN = qd_add(LgN, qd_mul(qd_from_d((double)k), qd_mul(ns->Bi[N - k][i * 7 + m], ns->Bk[k][m * 7 + i])));
    ns->Lg[N] = qd_div(LgN, qN);
    qd alpha = qd_div(qd_from_d(4.0), qd_from_d(9.0));
    qd sN = qd_zero();
    for (int k = 1; k <= N; ++k)
        sN = qd_add(sN, qd_mul(qd_from_d((double)k), qd_mul(alpha, qd_mul(ns->Lg[k], ns->s[N - k]))));
    ns->s[N] = qd_div(sN, qN);

    for (int i = 0; i < 7; ++i)
        for (int p = 0; p < 21; ++p) {
            int b = PAIR21_B[p], c = PAIR21_C[p];
            qd acc = qd_zero();
            for (int a = 0; a < 7; ++a) {
                int ti = TRIP35[a][b][c]; if (ti < 0) continue;
                int sg = TRIP35_SGN[a][b][c];
                qd ta = qd_zero();
                for (int r = 0; r <= N; ++r) ta = qd_add(ta, qd_mul(ns->Bi[r][i * 7 + a], ns->P35[N - r][ti]));
                acc = qd_add(acc, sg > 0 ? ta : qd_neg(ta));
            }
            ns->X[N][i * 21 + p] = acc;
        }
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j)
            for (int c = 0; c < 7; ++c) {
                qd acc = qd_zero();
                for (int b = 0; b < 7; ++b) {
                    int p = PAIR21[b][c]; if (p < 0) continue;
                    int sg = PAIR21_SGN[b][c];
                    qd ta = qd_zero();
                    for (int r = 0; r <= N; ++r) ta = qd_add(ta, qd_mul(ns->Bi[r][j * 7 + b], ns->X[N - r][i * 21 + p]));
                    acc = qd_add(acc, sg > 0 ? ta : qd_neg(ta));
                }
                ns->Y[N][(i * 7 + j) * 7 + c] = acc;
            }
    qd ZN[35];
    for (int ti = 0; ti < 35; ++ti) {
        int i = TRIP35_I[ti], j = TRIP35_J[ti], k = TRIP35_K[ti];
        qd acc = qd_zero();
        for (int c = 0; c < 7; ++c) {
            int ij = (i * 7 + j) * 7 + c;
            for (int r = 0; r <= N; ++r) acc = qd_add(acc, qd_mul(ns->Bi[r][k * 7 + c], ns->Y[N - r][ij]));
        }
        ZN[ti] = acc;
    }
    epsc35(G, ZN, ns->Cn[N]);
}

static qd rp_k(int a, qd kappa) {
    qd ca = qd_from_d((double)(12LL * a * (a + 2)));
    return qd_mul(qd_add(qd_from_d(-7.0), qd_sqrt(qd_add(qd_from_d(1.0), qd_mul(ca, kappa)))), qd_from_d(0.5));
}

static void build_d_blocks(const Geom *G, int a, qd sk, CMat d[5]) {
    if (a == 0) {
        for (int k = 0; k < 5; ++k) {
            cm_init(&d[k], G->d0[k].rows, G->d0[k].cols);
            for (int r = 0; r < d[k].rows; ++r)
                for (int c = 0; c < d[k].cols; ++c) *cm_at(&d[k], r, c) = cqd_smul(sk, cm_get(&G->d0[k], r, c));
        }
    } else {
        qd A = qd_from_d((double)(a + 1));
        qd r1 = qd_sqrt(qd_div(qd_sub(qd_mul(A, A), qd_from_d(1.0)), qd_from_d(3.0)));
        qd r2 = qd_sqrt(qd_div(qd_mul(qd_from_d(2.0), qd_sub(qd_mul(A, A), qd_from_d(4.0))), qd_from_d(5.0)));
        for (int k = 0; k < 5; ++k) {
            cm_init(&d[k], G->D0[k].rows, G->D0[k].cols);
            for (int r = 0; r < d[k].rows; ++r)
                for (int c = 0; c < d[k].cols; ++c) {
                    cqd v = cqd_add(cm_get(&G->D0[k], r, c),
                            cqd_add(cqd_smul(r1, cm_get(&G->D1[k], r, c)), cqd_smul(r2, cm_get(&G->D2[k], r, c))));
                    *cm_at(&d[k], r, c) = cqd_smul(sk, v);
                }
        }
    }
}

// Usage: ./g2_qd_kappa NMAX a_target kappa_str [geom_path] [stop_at_src(0|1)]
int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s NMAX a_target kappa_str [geom_path] [stop_at_src]\n", argv[0]);
        return 1;
    }
    int NMAX = atoi(argv[1]);
    int a_target = atoi(argv[2]);
    qd kappa = parse_qd(argv[3]);
    const char *geom_path = (argc > 4) ? argv[4] : "geom_80d.txt";
    int stop_at_src = (argc > 5) ? atoi(argv[5]) : 0;

    QD_PI = parse_qd("3.1415926535897932384626433832795028841971693993751058209749445923078164062862");
    init_indices();

    Geom G;
    load_geom(geom_path, &G);

    qd sk = qd_sqrt(kappa);
    qd lam1 = rp_k(2, kappa);

    // Compute x1(kappa) as exact kernel of M_2(lam1; kappa) aligned with G.x1
    cqd x1[13];
    if (fabs(qd_sub(kappa, qd_from_d(1.0)).x[0]) < 1e-60) {
        memcpy(x1, G.x1, sizeof(x1));
    } else {
        CMat d2[5]; build_d_blocks(&G, 2, sk, d2);
        CMat D3 = d_cone(d2, 3, lam1, 5, 8);
        CMat D4 = d_cone(d2, 4, lam1, 8, 5);
        CMat D4Tp = matmul(&D4, &G.Tp_REF);
        CMat M2; cm_init(&M2, D3.rows + D4.rows, 13);
        for (int r = 0; r < D3.rows; ++r) for (int c = 0; c < 13; ++c) *cm_at(&M2, r, c) = cm_get(&D3, r, c);
        for (int r = 0; r < D4.rows; ++r) for (int c = 0; c < 13; ++c) *cm_at(&M2, D3.rows + r, c) = cm_get(&D4Tp, r, c);
        JacobiSVD svd; jacobi_svd(&M2, &svd);
        cqd ov = cqd_zero(); qd nrm1 = qd_zero();
        for (int i = 0; i < 13; ++i) {
            ov = cqd_add(ov, cqd_mul(cqd_conj(G.x1[i]), cm_get(&svd.V, i, 12)));
            nrm1 = qd_add(nrm1, cqd_norm2(G.x1[i]));
        }
        qd abs_ov = cqd_abs(ov);
        cqd ph = cqd_smul(qd_sqrt(nrm1), cqd_sdiv(cqd_conj(ov), abs_ov));
        for (int i = 0; i < 13; ++i) x1[i] = cqd_mul(ph, cm_get(&svd.V, i, 12));
    }

    int M_quad = 2 * NMAX + 4;
    int nt = M_quad - 1;
    qd *thetas = malloc(nt * sizeof(qd)), *wts = malloc(nt * sizeof(qd));
    for (int k = 1; k < M_quad; ++k) {
        qd phi = qd_div(qd_mul(qd_from_d((double)k), QD_PI), qd_from_d((double)M_quad));
        thetas[k - 1] = qd_mul(phi, qd_from_d(0.5));
        qd sp, cp; qd_sincos(phi, &sp, &cp);
        wts[k - 1] = qd_mul(qd_div(qd_from_d(2.0), qd_from_d((double)M_quad)), qd_mul(sp, sp));
    }

    int nsec = NMAX + 1;
    cqd (*W_cache)[3] = calloc((size_t)nsec * nt, sizeof(*W_cache));
    #pragma omp parallel for schedule(dynamic)
    for (int si = 0; si < nsec; ++si) {
        int a = 2 * si;
        if (a == 0) {
            for (int t = 0; t < nt; ++t) W_cache[si * nt + t][0] = cqd_make(qd_from_d(1.0), qd_zero());
            continue;
        }
        int A = a + 1;
        qd qA = qd_from_d((double)A), qj = qd_mul(qd_from_d((double)a), qd_from_d(0.5));
        qd c0 = qd_div(qd_from_d(1.0), qA);
        qd denom1 = qd_mul(qA, qd_sqrt(qd_sub(qd_mul(qA, qA), qd_from_d(1.0))));
        qd rt3 = qd_sqrt(qd_from_d(3.0));
        qd sum_p2_sq = qd_zero();
        for (int idx = 0; idx < A; ++idx) {
            qd m = qd_mul(qd_from_d((double)(-a + 2 * idx)), qd_from_d(0.5));
            qd p2 = qd_sub(qd_mul(qd_from_d(3.0), qd_mul(m, m)), qd_mul(qj, qd_add(qj, qd_from_d(1.0))));
            sum_p2_sq = qd_add(sum_p2_sq, qd_mul(p2, p2));
        }
        qd denom2 = qd_mul(qd_sqrt(sum_p2_sq), qd_sqrt(qA));
        for (int t = 0; t < nt; ++t) {
            cqd s0 = cqd_zero(), s1 = cqd_zero(), s2 = cqd_zero();
            for (int idx = 0; idx < A; ++idx) {
                qd m = qd_mul(qd_from_d((double)(-a + 2 * idx)), qd_from_d(0.5));
                qd ang = qd_mul(qd_from_d(-4.0), qd_mul(thetas[t], m));
                qd sa, ca; qd_sincos(ang, &sa, &ca);
                cqd e = cqd_make(ca, sa);
                s0 = cqd_add(s0, cqd_smul(c0, e));
                qd c1 = qd_div(qd_mul(qd_from_d(2.0), qd_mul(rt3, m)), denom1);
                s1 = cqd_add(s1, cqd_smul(c1, e));
                qd p2 = qd_sub(qd_mul(qd_from_d(3.0), qd_mul(m, m)), qd_mul(qj, qd_add(qj, qd_from_d(1.0))));
                qd c2 = qd_div(p2, denom2);
                s2 = cqd_add(s2, cqd_smul(c2, e));
            }
            W_cache[si * nt + t][0] = s0; W_cache[si * nt + t][1] = s1; W_cache[si * nt + t][2] = s2;
        }
    }

    NodeSeries *nodes = malloc(nt * sizeof(NodeSeries));
    #pragma omp parallel for schedule(static)
    for (int t = 0; t < nt; ++t) {
        ns_init(&nodes[t], NMAX, &G);
        qd eta1[35];
        for (int c = 0; c < 35; ++c) {
            cqd acc = cqd_zero();
            for (int i = 0; i < 13; ++i)
                for (int m = 0; m < 3; ++m)
                    acc = cqd_add(acc, cqd_mul(x1[i], cqd_mul(G.B3_REF[i][c][m], W_cache[1 * nt + t][m])));
            eta1[c] = acc.re;
        }
        ns_commit_eta(&nodes[t], 1, &G, eta1);
    }

    CMat (*d_cache)[5] = malloc(nsec * sizeof(*d_cache));
    for (int si = 0; si < nsec; ++si) build_d_blocks(&G, 2 * si, sk, d_cache[si]);

    qd (*SN_slice)[35] = malloc(nt * sizeof(*SN_slice));
    cqd (*x_sol)[13] = calloc(nsec, sizeof(*x_sol));
    int *has_sol = calloc(nsec, sizeof(int));

    qd max_wres = qd_zero();
    cqd target_src[13], target_x[13];
    for (int i = 0; i < 13; ++i) { target_src[i] = cqd_zero(); target_x[i] = cqd_zero(); }

    for (int N = 2; N <= NMAX; ++N) {
        qd lam = qd_mul(qd_from_d((double)N), lam1);
        #pragma omp parallel for schedule(static)
        for (int t = 0; t < nt; ++t) ns_preview_SN(&nodes[t], N, &G, SN_slice[t]);

        int n_act = N + 1;
        memset(has_sol, 0, n_act * sizeof(int));
        qd step_res = qd_zero();

        #pragma omp parallel for schedule(dynamic)
        for (int si = 0; si < n_act; ++si) {
            int a = 2 * si;
            if (N == NMAX && stop_at_src && a != a_target) continue;
            int n4 = (a == 0) ? 5 : 13;
            int n3 = (a == 0) ? 5 : 13;
            int nm = (a == 0) ? 1 : 3;
            cqd Gcm[35][3];
            for (int c = 0; c < 35; ++c)
                for (int m = 0; m < nm; ++m) {
                    cqd acc = cqd_zero();
                    for (int t = 0; t < nt; ++t) {
                        qd wS = qd_mul(wts[t], SN_slice[t][c]);
                        acc = cqd_add(acc, cqd_smul(wS, cqd_conj(W_cache[si * nt + t][m])));
                    }
                    Gcm[c][m] = acc;
                }
            qd A2 = qd_from_d((double)((long long)(a + 1) * (a + 1)));
            cqd src[13]; qd nrm2 = qd_zero();
            for (int i = 0; i < n4; ++i) {
                cqd acc = cqd_zero();
                for (int c = 0; c < 35; ++c)
                    for (int m = 0; m < nm; ++m) {
                        cqd b4 = (a == 0) ? G.B4_0[i][c][0] : G.B4_REF[i][c][m];
                        acc = cqd_add(acc, cqd_mul(cqd_conj(b4), Gcm[c][m]));
                    }
                src[i] = cqd_smul(A2, acc);
                nrm2 = qd_add(nrm2, cqd_norm2(src[i]));
            }
            if (N == NMAX && a == a_target) {
                for (int i = 0; i < 13; ++i) target_src[i] = src[i];
                if (stop_at_src) continue;
            }
            qd nrm = qd_sqrt(nrm2);
            if (nrm.x[0] < 1e-58) continue;

            int n2 = (a == 0) ? 1 : 5, n3b = (a == 0) ? 4 : 8, n4b = (a == 0) ? 1 : 5;
            CMat D3 = d_cone(d_cache[si], 3, lam, n2, n3b);
            CMat D4 = d_cone(d_cache[si], 4, lam, n3b, n4b);
            cqd dS[MAXR]; qd dS2 = qd_zero();
            for (int r = 0; r < D4.rows; ++r) {
                cqd acc = cqd_zero();
                for (int c = 0; c < D4.cols; ++c) acc = cqd_add(acc, cqd_mul(cm_get(&D4, r, c), src[c]));
                dS[r] = acc; dS2 = qd_add(dS2, cqd_norm2(acc));
            }
            qd dS_nrm = qd_sqrt(dS2);
            if (dS_nrm.x[0] < 1e-55 * nrm.x[0]) continue;
            const CMat *Tp = (a == 0) ? &G.Tp_0 : &G.Tp_REF;
            CMat D4Tp = matmul(&D4, Tp);
            CMat M; cm_init(&M, D3.rows + D4.rows, n3);
            for (int r = 0; r < D3.rows; ++r) for (int c = 0; c < n3; ++c) *cm_at(&M, r, c) = cm_get(&D3, r, c);
            for (int r = 0; r < D4.rows; ++r) for (int c = 0; c < n3; ++c) *cm_at(&M, D3.rows + r, c) = cm_get(&D4Tp, r, c);

            JacobiSVD svd; jacobi_svd(&M, &svd);
            qd tol = qd_mul(qd_from_d(1e-52), svd.S[0]);
            cqd x[13]; for (int i = 0; i < 13; ++i) x[i] = cqd_zero();
            for (int j = 0; j < n3; ++j) {
                if (qd_lt(svd.S[j], tol)) continue;
                cqd ip = cqd_zero();
                for (int r = 0; r < D4.rows; ++r)
                    ip = cqd_add(ip, cqd_mul(cqd_conj(cm_get(&svd.U, D3.rows + r, j)), cqd_neg(dS[r])));
                cqd coeff = cqd_sdiv(ip, svd.S[j]);
                for (int i = 0; i < n3; ++i) x[i] = cqd_add(x[i], cqd_mul(coeff, cm_get(&svd.V, i, j)));
            }
            qd res2 = qd_zero();
            for (int r = 0; r < M.rows; ++r) {
                cqd acc = cqd_zero();
                for (int c = 0; c < n3; ++c) acc = cqd_add(acc, cqd_mul(cm_get(&M, r, c), x[c]));
                cqd tgt = (r >= D3.rows) ? cqd_neg(dS[r - D3.rows]) : cqd_zero();
                res2 = qd_add(res2, cqd_norm2(cqd_sub(acc, tgt)));
            }
            qd rel = qd_div(qd_sqrt(res2), dS_nrm);
            #pragma omp critical
            { if (qd_lt(step_res, rel)) step_res = rel; }

            for (int i = 0; i < n3; ++i) x_sol[si][i] = x[i];
            has_sol[si] = 1;
            if (N == NMAX && a == a_target) for (int i = 0; i < 13; ++i) target_x[i] = x[i];
        }
        if (qd_lt(max_wres, step_res)) max_wres = step_res;

        if (N == NMAX) break;

        #pragma omp parallel for schedule(static)
        for (int t = 0; t < nt; ++t) {
            qd etaN[35];
            for (int c = 0; c < 35; ++c) {
                cqd acc = cqd_zero();
                for (int si = 0; si < n_act; ++si) {
                    if (!has_sol[si]) continue;
                    int a = 2 * si;
                    if (a == 0) {
                        for (int i = 0; i < 5; ++i)
                            acc = cqd_add(acc, cqd_mul(x_sol[si][i], cqd_mul(G.B3_0[i][c][0], W_cache[si * nt + t][0])));
                    } else {
                        for (int i = 0; i < 13; ++i)
                            for (int m = 0; m < 3; ++m)
                                acc = cqd_add(acc, cqd_mul(x_sol[si][i], cqd_mul(G.B3_REF[i][c][m], W_cache[si * nt + t][m])));
                    }
                }
                etaN[c] = acc.re;
            }
            ns_commit_eta(&nodes[t], N, &G, etaN);
        }
    }

    // Compute exact w0(a_target, kappa) via left singular vector of M(a_target, rp + 1e-22)
    int sit = a_target / 2;
    qd rp_t = rp_k(a_target, kappa);
    qd eps_w = parse_qd("1e-22");
    CMat D3p = d_cone(d_cache[sit], 3, qd_add(rp_t, eps_w), 5, 8);
    CMat D4p = d_cone(d_cache[sit], 4, qd_add(rp_t, eps_w), 8, 5);
    CMat D4pTp = matmul(&D4p, &G.Tp_REF);
    CMat Mp; cm_init(&Mp, D3p.rows + D4p.rows, 13);
    for (int r = 0; r < D3p.rows; ++r) for (int c = 0; c < 13; ++c) *cm_at(&Mp, r, c) = cm_get(&D3p, r, c);
    for (int r = 0; r < D4p.rows; ++r) for (int c = 0; c < 13; ++c) *cm_at(&Mp, D3p.rows + r, c) = cm_get(&D4pTp, r, c);
    JacobiSVD svdp; jacobi_svd(&Mp, &svdp);
    // ybot = U[13:20, 12], w0 = D4(rp)^H ybot normalized
    CMat D4r = d_cone(d_cache[sit], 4, rp_t, 8, 5);
    cqd w0[13]; qd w0n2 = qd_zero();
    for (int c = 0; c < 13; ++c) {
        cqd acc = cqd_zero();
        for (int r = 0; r < 7; ++r)
            acc = cqd_add(acc, cqd_mul(cqd_conj(cm_get(&D4r, r, c)), cm_get(&svdp.U, 13 + r, 12)));
        w0[c] = acc; w0n2 = qd_add(w0n2, cqd_norm2(acc));
    }
    qd w0n = qd_sqrt(w0n2);
    for (int c = 0; c < 13; ++c) w0[c] = cqd_sdiv(w0[c], w0n);

    cqd proj = cqd_zero(); qd s2 = qd_zero(), x2 = qd_zero();
    for (int i = 0; i < 13; ++i) {
        proj = cqd_add(proj, cqd_mul(cqd_conj(w0[i]), target_src[i]));
        s2 = qd_add(s2, cqd_norm2(target_src[i]));
        x2 = qd_add(x2, cqd_norm2(target_x[i]));
    }
    qd Delta = qd_sub(qd_mul(qd_from_d((double)NMAX), lam1), rp_t);
    qd abs_proj = cqd_abs(proj), nS = qd_sqrt(s2), nX = qd_sqrt(x2);
    char bD[80], bP[80], bS[80], bX[80], bDX[80], bR[80];
    qd_to_str(Delta, 20, bD);
    qd_to_str(abs_proj, 25, bP);
    qd_to_str(nS, 20, bS);
    qd_to_str(nX, 20, bX);
    qd_to_str(qd_mul(qd_abs(Delta), nX), 20, bDX);
    qd_to_str(max_wres, 8, bR);
    printf("N=%d a=%d Delta=%s |<w0,S>|=%s ||S||=%s ||u||=%s |Delta|*||u||=%s max_wres=%s\n",
           NMAX, a_target, bD, bP, bS, bX, bDX, bR);

    for (int t = 0; t < nt; ++t) ns_free(&nodes[t]);
    free(nodes); free(thetas); free(wts); free(W_cache); free(d_cache); free(SN_slice); free(x_sol); free(has_sol);
    free(G.F3); free(G.B_sparse);
    return 0;
}
