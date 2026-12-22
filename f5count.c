/* Accelerateur exact pour le comptage N_r = |C(F_{5^r})|, r=1..5.
   Port fidele de hzk113_paso6_tools.count_N_fast (F5q log/exp). */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define P 5
#define MAXR 5
#define MAXQ 3125
#define MAXD 24

typedef struct {
    int r, q;
    int f[MAXR + 2];
    int logt[MAXQ];
    int expt[MAXQ];
    int negt[MAXQ];
    int sqt[MAXQ];
    int invt[MAXQ];
    int chi[MAXQ];
    int sqrttab[MAXQ];
    uint16_t *addt; /* q*q */
} Field;

static const int IRRED[MAXR + 1][7] = {
    {0,0,0,0,0,0,0},
    {0,1,0,0,0,0,0},          /* r=1: [0,1] */
    {1,1,1,0,0,0,0},          /* r=2: [1,1,1] */
    {1,0,1,1,0,0,0},          /* r=3: [1,0,1,1] */
    {1,0,1,1,1,0,0},          /* r=4: [1,0,1,1,1] */
    {1,0,0,0,4,1,0},          /* r=5: [1,0,0,0,4,1] */
};
static const int GENS[MAXR + 1] = {0, 2, 7, 7, 30, 7};

static Field FIELDS[MAXR + 1];
static int INITED = 0;

static inline int add_digits(int a, int b, int r) {
    int res = 0, place = 1;
    for (int i = 0; i < r; i++) {
        int da = a % P, db = b % P;
        res += ((da + db) % P) * place;
        a /= P; b /= P; place *= P;
    }
    return res;
}
static inline int neg_digits(int a, int r) {
    int res = 0, place = 1;
    for (int i = 0; i < r; i++) {
        int da = a % P;
        res += ((P - da) % P) * place;
        a /= P; place *= P;
    }
    return res;
}
static inline void int_to_poly(int x, int r, int *out) {
    for (int i = 0; i < r; i++) { out[i] = x % P; x /= P; }
}
static inline int poly_to_int(const int *a, int r) {
    int res = 0, place = 1;
    for (int i = 0; i < r; i++) { res += a[i] * place; place *= P; }
    return res;
}

/* mod polynomial f (degree r) */
static void raw_poly_mod(int *a, int len, const Field *F) {
    int df = F->r;
    for (int i = len - 1; i >= df; i--) {
        int coef = a[i] % P;
        if (coef) {
            int shift = i - df;
            for (int j = 0; j <= df; j++)
                a[j + shift] = ((a[j + shift] - coef * F->f[j]) % P + P) % P;
        }
    }
}
static int raw_mul(int a, int b, const Field *F) {
    if (a == 0 || b == 0) return 0;
    int pa[MAXR], pb[MAXR], c[2 * MAXR];
    int_to_poly(a, F->r, pa);
    int_to_poly(b, F->r, pb);
    memset(c, 0, sizeof(c));
    for (int i = 0; i < F->r; i++)
        for (int j = 0; j < F->r; j++)
            c[i + j] = (c[i + j] + pa[i] * pb[j]) % P;
    raw_poly_mod(c, 2 * F->r - 1, F);
    return poly_to_int(c, F->r);
}

static void init_field(int r) {
    Field *F = &FIELDS[r];
    memset(F, 0, sizeof(Field));
    F->r = r;
    int q = 1; for (int i = 0; i < r; i++) q *= P;
    F->q = q;
    for (int i = 0; i <= r; i++) F->f[i] = IRRED[r][i];
    int gen = GENS[r];
    /* log/exp tables from raw multiplication */
    for (int i = 0; i < q; i++) F->logt[i] = -1;
    int val = 1;
    for (int k = 0; k < q - 1; k++) {
        F->expt[k] = val;
        F->logt[val] = k;
        val = raw_mul(val, gen, F);
    }
    for (int x = 0; x < q; x++) {
        if (x == 0) { F->negt[x] = 0; F->sqt[x] = 0; F->chi[x] = 0; F->invt[x] = 0; }
        else {
            F->negt[x] = neg_digits(x, r);
            F->sqt[x] = F->expt[(2 * F->logt[x]) % (q - 1)];
            F->chi[x] = (F->logt[x] % 2 == 0) ? 1 : -1;
            F->invt[x] = F->expt[(q - 1 - F->logt[x]) % (q - 1)];
        }
    }
    F->sqt[0] = 0;
    for (int i = 0; i < q; i++) F->sqrttab[i] = -1;
    for (int x = 0; x < q; x++) {
        int s = F->sqt[x];
        if (F->sqrttab[s] == -1) F->sqrttab[s] = x;
    }
    /* add table */
    F->addt = (uint16_t *)malloc((size_t)q * q * sizeof(uint16_t));
    for (int a = 0; a < q; a++)
        for (int b = 0; b < q; b++)
            F->addt[(size_t)a * q + b] = (uint16_t)add_digits(a, b, r);
}

static inline int fmul(const Field *F, int a, int b) {
    if (a == 0 || b == 0) return 0;
    int s = F->logt[a] + F->logt[b];
    int qm1 = F->q - 1;
    if (s >= qm1) s -= qm1;
    return F->expt[s];
}
static inline int fadd(const Field *F, int a, int b) {
    return F->addt[(size_t)a * F->q + b];
}
static inline int fneg(const Field *F, int a) { return F->negt[a]; }
static inline int fsc(const Field *F, int v, int k) {
    k %= P;
    if (k == 0 || v == 0) return 0;
    return fmul(F, k, v);
}

typedef struct { int c[MAXD]; int n; } Poly;

static void ptrim(Poly *a) { while (a->n > 0 && a->c[a->n - 1] == 0) a->n--; }

static Poly padd(const Field *F, const Poly *a, const Poly *b, int sign) {
    Poly out; out.n = a->n > b->n ? a->n : b->n;
    for (int i = 0; i < out.n; i++) {
        int x = i < a->n ? a->c[i] : 0;
        int y = i < b->n ? b->c[i] : 0;
        if (sign < 0 && y) y = fneg(F, y);
        out.c[i] = fadd(F, x, y);
    }
    ptrim(&out);
    return out;
}
static Poly psub(const Field *F, const Poly *a, const Poly *b) {
    Poly out; out.n = a->n > b->n ? a->n : b->n;
    for (int i = 0; i < out.n; i++) {
        int x = i < a->n ? a->c[i] : 0;
        int y = i < b->n ? b->c[i] : 0;
        out.c[i] = fadd(F, x, y ? fneg(F, y) : 0);
    }
    ptrim(&out);
    return out;
}
static Poly pscale(const Field *F, const Poly *a, int s) {
    Poly out; out.n = a->n;
    for (int i = 0; i < a->n; i++) out.c[i] = fmul(F, a->c[i], s);
    ptrim(&out);
    return out;
}
static Poly pmul(const Field *F, const Poly *a, const Poly *b) {
    Poly out; out.n = 0;
    if (a->n == 0 || b->n == 0) return out;
    int n = a->n + b->n - 1;
    for (int i = 0; i < n; i++) out.c[i] = 0;
    out.n = n;
    for (int i = 0; i < a->n; i++) {
        if (!a->c[i]) continue;
        for (int j = 0; j < b->n; j++) {
            if (!b->c[j]) continue;
            int prod = fmul(F, a->c[i], b->c[j]);
            out.c[i + j] = fadd(F, out.c[i + j], prod);
        }
    }
    ptrim(&out);
    return out;
}
static void pdivmod(const Field *F, const Poly *a0, const Poly *b0, Poly *q, Poly *r) {
    Poly a = *a0;
    ptrim(&a);
    Poly b; b.n = b0->n;
    for (int i = 0; i < b.n; i++) b.c[i] = b0->c[i];
    ptrim(&b);
    q->n = 0; r->n = 0;
    if (b.n == 0) return;
    int db = b.n - 1;
    int invlead = F->invt[b.c[db]];
    int qn = a.n >= b.n ? a.n - b.n + 1 : 0;
    for (int i = 0; i < qn; i++) q->c[i] = 0;
    q->n = qn;
    while (a.n > 0 && a.n - 1 >= db) {
        int coef = fmul(F, a.c[a.n - 1], invlead);
        int shift = a.n - 1 - db;
        q->c[shift] = coef;
        for (int i = 0; i <= db; i++) {
            int sub = fmul(F, coef, b.c[i]);
            a.c[i + shift] = fadd(F, a.c[i + shift], sub ? fneg(F, sub) : 0);
        }
        ptrim(&a);
    }
    ptrim(q);
    r->n = a.n;
    for (int i = 0; i < a.n; i++) r->c[i] = a.c[i];
    ptrim(r);
}
static Poly pgcd(const Field *F, Poly a, Poly b) {
    ptrim(&a); ptrim(&b);
    while (b.n > 0) {
        Poly q, r;
        pdivmod(F, &a, &b, &q, &r);
        a = b; b = r;
    }
    if (a.n > 0) {
        int inv = F->invt[a.c[a.n - 1]];
        for (int i = 0; i < a.n; i++) a.c[i] = fmul(F, a.c[i], inv);
    }
    return a;
}
static int peval(const Field *F, const Poly *a, int x) {
    int val = 0;
    for (int i = a->n - 1; i >= 0; i--)
        val = fadd(F, fmul(F, val, x), a->c[i]);
    return val;
}
static void pmod(const Field *F, const Poly *a, const Poly *modp, Poly *out) {
    Poly q;
    pdivmod(F, a, modp, &q, out);
}
static Poly ppowmod(const Field *F, Poly basep, int e, const Poly *modp) {
    Poly res; res.n = 1; res.c[0] = 1;
    Poly b;
    pdivmod(F, &basep, modp, &(Poly){0}, &b);
    while (e) {
        if (e & 1) {
            Poly t = pmul(F, &res, &b);
            pdivmod(F, &t, modp, &(Poly){0}, &res);
        }
        Poly t2 = pmul(F, &b, &b);
        pdivmod(F, &t2, modp, &(Poly){0}, &b);
        e >>= 1;
    }
    return res;
}
static int count_roots_Fq(const Field *F, const Poly *poly0) {
    Poly poly = *poly0;
    ptrim(&poly);
    if (poly.n == 0) return F->q;
    if (poly.n == 1) return 0;
    if (poly.n == 2) return 1;
    Poly x; x.n = 2; x.c[0] = 0; x.c[1] = 1;
    Poly xq = ppowmod(F, x, F->q, &poly);
    Poly diff = psub(F, &xq, &x);
    Poly g = pgcd(F, diff, poly);
    int out = g.n - 1;
    return out > 0 ? out : 0;
}
static int count_quad_roots(const Field *F, int A, int B, int C) {
    if (A != 0) {
        int fourAC = fmul(F, 4, fmul(F, A, C));
        int D = fadd(F, F->sqt[B], fourAC ? fneg(F, fourAC) : 0);
        return 1 + F->chi[D];
    }
    if (B != 0) return 1;
    if (C == 0) return F->q;
    return 0;
}

/* solve_quad: fills roots[2], returns nroots; -1 means all q roots */
static int solve_quad(const Field *F, int A, int B, int C, int *roots) {
    if (A != 0) {
        int fourAC = fmul(F, 4, fmul(F, A, C));
        int D = fadd(F, F->sqt[B], fourAC ? fneg(F, fourAC) : 0);
        int inv2A = fmul(F, 3, F->invt[A]);
        if (D == 0) {
            roots[0] = fmul(F, F->negt[B], inv2A);
            return 1;
        }
        if (F->chi[D] == -1) return 0;
        int r = F->sqrttab[D];
        roots[0] = fmul(F, fadd(F, F->negt[B], r), inv2A);
        roots[1] = fmul(F, fadd(F, F->negt[B], F->negt[r]), inv2A);
        return 2;
    }
    if (B != 0) {
        roots[0] = fmul(F, F->negt[C], F->invt[B]);
        return 1;
    }
    if (C == 0) return -1;
    return 0;
}

static int count_w_fast(const Field *F, const int *p, int x3, int x4) {
    int q = F->q;
    int q00=p[0],q33=p[1],q44=p[2],q03=p[3],q04=p[4],q34=p[5];
    int d00=p[6],d33=p[7],d44=p[8],d03=p[9],d04=p[10],d34=p[11];
    int e01=p[12],e13=p[13],e14=p[14],e02=p[15],e23=p[16],e24=p[17],e12=p[18];
    int c00=p[19],c11=p[20],c22=p[21],c33=p[22],c44=p[23];
    int c01=p[24],c02=p[25],c03=p[26],c04=p[27],c12=p[28],c13=p[29],c14=p[30];
    int c23=p[31],c24=p[32],c34=p[33];
    int x3s = F->sqt[x3], x4s = F->sqt[x4], x34 = fmul(F, x3, x4);
    int B0 = fadd(F, fsc(F, x3, q03), fsc(F, x4, q04));
    int C0 = fadd(F, fadd(F, fsc(F, x3s, q33), fsc(F, x4s, q44)), fsc(F, x34, q34));
    int roots0[2];
    int nr0 = solve_quad(F, q00 % P, B0, C0, roots0);
    if (nr0 == 0) return 0;
    long total = 0;
    int start = 0, end = nr0;
    if (nr0 == -1) { start = 0; end = q; }
    for (int ii = start; ii < end; ii++) {
        int x0 = (nr0 == -1) ? ii : roots0[ii];
        int x0s = F->sqt[x0];
        int x03 = fmul(F, x0, x3);
        int x04 = fmul(F, x0, x4);
        int A1 = fadd(F, fadd(F, fsc(F, x0, e01), fsc(F, x3, e13)), fsc(F, x4, e14));
        int B1 = fadd(F, fadd(F, fsc(F, x0, e02), fsc(F, x3, e23)), fsc(F, x4, e24));
        int C1 = fadd(F, fadd(F, fsc(F, x0s, d00), fsc(F, x3s, d33)),
                      fadd(F, fsc(F, x4s, d44),
                           fadd(F, fsc(F, x03, d03),
                                fadd(F, fsc(F, x04, d04), fsc(F, x34, d34)))));
        int L1 = fadd(F, fadd(F, fsc(F, x0, c01), fsc(F, x3, c13)), fsc(F, x4, c14));
        int L2 = fadd(F, fadd(F, fsc(F, x0, c02), fsc(F, x3, c23)), fsc(F, x4, c24));
        int K0 = fadd(F, fadd(F, fsc(F, x0s, c00), fsc(F, x3s, c33)),
                      fadd(F, fsc(F, x4s, c44),
                           fadd(F, fsc(F, x03, c03),
                                fadd(F, fsc(F, x04, c04), fsc(F, x34, c34)))));
        if (e12 != 0) {
            Poly Dlin; Dlin.n = 2; Dlin.c[0] = A1; Dlin.c[1] = e12;
            Poly Nlin; Nlin.n = 2; Nlin.c[0] = C1; Nlin.c[1] = B1;
            Poly R1c; R1c.n = 2; R1c.c[0] = L1; R1c.c[1] = c12;
            Poly R0c; R0c.n = 3; R0c.c[0] = K0; R0c.c[1] = L2; R0c.c[2] = c22;
            Poly NN = pmul(F, &Nlin, &Nlin);
            Poly t1 = pscale(F, &NN, c11);
            Poly R1N = pmul(F, &R1c, &Nlin);
            Poly Dneg = pscale(F, &Dlin, P - 1);
            Poly t2 = pmul(F, &R1N, &Dneg);
            Poly DD = pmul(F, &Dlin, &Dlin);
            Poly t3 = pmul(F, &R0c, &DD);
            Poly t12 = padd(F, &t1, &t2, 1);
            Poly polyF = padd(F, &t12, &t3, 1);
            int rD = fmul(F, F->negt[A1], F->invt[e12]);
            int cnt = count_roots_Fq(F, &polyF);
            if (polyF.n > 0 && peval(F, &polyF, rD) == 0) cnt--;
            int NrD = fadd(F, fmul(F, B1, rD), C1);
            if (NrD == 0) {
                int R2v = c11;
                int R1v = fadd(F, L1, fsc(F, rD, c12));
                int R0v = fadd(F, fadd(F, K0, fsc(F, F->sqt[rD], c22)), fmul(F, L2, rD));
                cnt += count_quad_roots(F, R2v, R1v, R0v);
            }
            total += cnt;
        } else {
            if (A1 != 0) {
                Poly N; N.n = 2; N.c[0] = C1; N.c[1] = B1;
                Poly R1c; R1c.n = 2; R1c.c[0] = L1; R1c.c[1] = c12;
                Poly R0c; R0c.n = 3; R0c.c[0] = K0; R0c.c[1] = L2; R0c.c[2] = c22;
                Poly NN = pmul(F, &N, &N);
                Poly t1 = pscale(F, &NN, c11);
                Poly R1N = pmul(F, &R1c, &N);
                Poly sA; sA.n = 1; sA.c[0] = F->negt[A1];
                Poly t2 = pmul(F, &R1N, &sA);
                Poly t3 = pscale(F, &R0c, F->sqt[A1]);
                Poly t12 = padd(F, &t1, &t2, 1);
                Poly polyF = padd(F, &t12, &t3, 1);
                total += count_roots_Fq(F, &polyF);
            } else if (B1 != 0) {
                int x2v = fmul(F, F->negt[C1], F->invt[B1]);
                int R2v = c11;
                int R1v = fadd(F, L1, fsc(F, x2v, c12));
                int R0v = fadd(F, fadd(F, K0, fsc(F, F->sqt[x2v], c22)), fmul(F, L2, x2v));
                total += count_quad_roots(F, R2v, R1v, R0v);
            } else {
                if (C1 != 0) continue;
                for (int x1 = 0; x1 < q; x1++) {
                    int A2 = c22;
                    int B2 = fadd(F, fsc(F, x1, c12), L2);
                    int C2 = fadd(F, fadd(F, K0, fsc(F, F->sqt[x1], c11)), fmul(F, L1, x1));
                    total += count_quad_roots(F, A2, B2, C2);
                }
            }
        }
    }
    return (int)total;
}

static int count_N_fast(const Field *F, const int *p) {
    int q = F->q;
    long total = 0;
    for (int t = 0; t < q; t++) total += count_w_fast(F, p, 1, t);
    total += count_w_fast(F, p, 0, 1);
    int e12 = p[18] % P, c11 = p[20] % P, c22 = p[21] % P, c12 = p[28] % P;
    int M = 0;
    if (e12 != 0) {
        M = (c11 == 0 ? 1 : 0) + (c22 == 0 ? 1 : 0);
    } else {
        int a = c11, b = c12, c = c22;
        if (a == 0 && b == 0 && c == 0) M = q + 1;
        else if (a != 0) {
            int D = ((b * b - 4 * a * c) % P + P) % P;
            M = 1 + F->chi[D];
        } else {
            M = 1 + (b != 0 ? 1 : 0);
        }
    }
    return (int)(total + M);
}

void f5_init(void) {
    if (INITED) return;
    for (int r = 1; r <= MAXR; r++) init_field(r);
    INITED = 1;
}

void f5_counts(const int *params, long *out5) {
    f5_init();
    int pm[34];
    for (int i = 0; i < 34; i++) pm[i] = ((params[i] % P) + P) % P;
    for (int r = 1; r <= MAXR; r++) out5[r - 1] = count_N_fast(&FIELDS[r], pm);
}

int f5_count_one(const int *params, int r) {
    f5_init();
    int pm[34];
    for (int i = 0; i < 34; i++) pm[i] = ((params[i] % P) + P) % P;
    return count_N_fast(&FIELDS[r], pm);
}
