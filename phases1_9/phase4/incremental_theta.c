
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef struct {
    int P;
    int K;
    double fac_B;
    /* IOTA7_3: for each i in 0..6, a in 0..20, sparse entries: actually each (i, a) has at most 1 nonzero b in 0..34 with sign +/-1 */
    int iota_b[7][21];
    double iota_s[7][21];
    /* Grouping of 210 triples by a in 0..20: 10 triples per a */
    int grp_tb[21][10];
    int grp_tc[21][10];
    double grp_s[21][10];
    /* T_MAP: 210 entries */
    int tmap_b[210];
    int tmap_p0[210];
    int tmap_p1[210];
    int tmap_p2[210];
    double tmap_s[210];
    /* COMP4: 35 entries */
    int comp4_c0[35];
    int comp4_c1[35];
    int comp4_c2[35];
    double comp4_s[35];

    /* Persistent per-point power series arrays */
    /* Layout: [p * stride_p + k * stride_k + ...] so each point p is contiguous in memory! */
    double *phi;     /* P * (K+1) * 35 */
    double *ip;      /* P * (K+1) * 7 * 21 */
    double *Q;       /* P * (K+1) * 7 * 21 */
    double *B;       /* P * (K+1) * 49 */
    double *invB;    /* P * (K+1) * 49 */
    double *tr_iBBp; /* P * (K+1) */
    double *detB;    /* P * (K+1) */
    double *dm19;    /* P * (K+1) */
    double *dp19;    /* P * (K+1) */
    double *G;       /* P * (K+1) * 49 */
    double *invG;    /* P * (K+1) * 49 */
    double *T1;      /* P * (K+1) * 343 */
    double *T2;      /* P * (K+1) * 343 */
    double *T3c;     /* P * (K+1) * 35 (only COMP4 entries needed!) */
    double *th;      /* P * (K+1) * 35 */
} IncTheta;

IncTheta* it_create(
    int P, int K, double fac_B,
    const int *iota_b, const double *iota_s,
    const int *grp_tb, const int *grp_tc, const double *grp_s,
    const int *tmap_b, const int *tmap_p0, const int *tmap_p1, const int *tmap_p2, const double *tmap_s,
    const int *comp4_c0, const int *comp4_c1, const int *comp4_c2, const double *comp4_s
) {
    IncTheta *st = (IncTheta*)calloc(1, sizeof(IncTheta));
    if (!st) return NULL;
    st->P = P;
    st->K = K;
    st->fac_B = fac_B;
    memcpy(st->iota_b, iota_b, sizeof(st->iota_b));
    memcpy(st->iota_s, iota_s, sizeof(st->iota_s));
    memcpy(st->grp_tb, grp_tb, sizeof(st->grp_tb));
    memcpy(st->grp_tc, grp_tc, sizeof(st->grp_tc));
    memcpy(st->grp_s, grp_s, sizeof(st->grp_s));
    memcpy(st->tmap_b, tmap_b, sizeof(st->tmap_b));
    memcpy(st->tmap_p0, tmap_p0, sizeof(st->tmap_p0));
    memcpy(st->tmap_p1, tmap_p1, sizeof(st->tmap_p1));
    memcpy(st->tmap_p2, tmap_p2, sizeof(st->tmap_p2));
    memcpy(st->tmap_s, tmap_s, sizeof(st->tmap_s));
    memcpy(st->comp4_c0, comp4_c0, sizeof(st->comp4_c0));
    memcpy(st->comp4_c1, comp4_c1, sizeof(st->comp4_c1));
    memcpy(st->comp4_c2, comp4_c2, sizeof(st->comp4_c2));
    memcpy(st->comp4_s, comp4_s, sizeof(st->comp4_s));

    size_t PK = (size_t)P * (size_t)(K + 1);
    st->phi     = (double*)calloc(PK * 35,  sizeof(double));
    st->ip      = (double*)calloc(PK * 147, sizeof(double));
    st->Q       = (double*)calloc(PK * 147, sizeof(double));
    st->B       = (double*)calloc(PK * 49,  sizeof(double));
    st->invB    = (double*)calloc(PK * 49,  sizeof(double));
    st->tr_iBBp = (double*)calloc(PK,       sizeof(double));
    st->detB    = (double*)calloc(PK,       sizeof(double));
    st->dm19    = (double*)calloc(PK,       sizeof(double));
    st->dp19    = (double*)calloc(PK,       sizeof(double));
    st->G       = (double*)calloc(PK * 49,  sizeof(double));
    st->invG    = (double*)calloc(PK * 49,  sizeof(double));
    st->T1      = (double*)calloc(PK * 343, sizeof(double));
    st->T2      = (double*)calloc(PK * 343, sizeof(double));
    st->T3c     = (double*)calloc(PK * 35,  sizeof(double));
    st->th      = (double*)calloc(PK * 35,  sizeof(double));
    return st;
}

void it_destroy(IncTheta *st) {
    if (!st) return;
    free(st->phi); free(st->ip); free(st->Q);
    free(st->B); free(st->invB); free(st->tr_iBBp);
    free(st->detB); free(st->dm19); free(st->dp19);
    free(st->G); free(st->invG);
    free(st->T1); free(st->T2); free(st->T3c); free(st->th);
    free(st);
}

void it_update(IncTheta *st, int k, const double *phi_k_in, double *th_k_out) {
    const int P = st->P;
    const int K1 = st->K + 1;
    const double fac_B = st->fac_B;

    #pragma omp parallel for schedule(static)
    for (int p = 0; p < P; p++) {
        size_t base_pk = (size_t)p * K1;
        double *phi_p     = st->phi     + base_pk * 35;
        double *ip_p      = st->ip      + base_pk * 147;
        double *Q_p       = st->Q       + base_pk * 147;
        double *B_p       = st->B       + base_pk * 49;
        double *invB_p    = st->invB    + base_pk * 49;
        double *tr_p      = st->tr_iBBp + base_pk;
        double *detB_p    = st->detB    + base_pk;
        double *dm19_p    = st->dm19    + base_pk;
        double *dp19_p    = st->dp19    + base_pk;
        double *G_p       = st->G       + base_pk * 49;
        double *invG_p    = st->invG    + base_pk * 49;
        double *T1_p      = st->T1      + base_pk * 343;
        double *T2_p      = st->T2      + base_pk * 343;
        double *T3c_p     = st->T3c     + base_pk * 35;
        double *th_p      = st->th      + base_pk * 35;

        /* 1. Store phi_k and compute ip[k][i][a] */
        double *pk = phi_p + (size_t)k * 35;
        memcpy(pk, phi_k_in + (size_t)p * 35, 35 * sizeof(double));
        double *ipk = ip_p + (size_t)k * 147;
        for (int i = 0; i < 7; i++) {
            double *ipki = ipk + i * 21;
            for (int a = 0; a < 21; a++) {
                int b = st->iota_b[i][a];
                ipki[a] = (b >= 0) ? (st->iota_s[i][a] * pk[b]) : 0.0;
            }
        }

        /* 2. Compute Q[k][j][a] = sum_{m=0..k} sum_{r=0..9} grp_s[a][r] * ip[m][j][tb] * phi[k-m][tc] */
        double *Qk = Q_p + (size_t)k * 147;
        memset(Qk, 0, 147 * sizeof(double));
        for (int m = 0; m <= k; m++) {
            const double *ipm = ip_p + (size_t)m * 147;
            const double *phir = phi_p + (size_t)(k - m) * 35;
            for (int a = 0; a < 21; a++) {
                /* Pre-fetch 10 phi[k-m][tc] * grp_s[a][r] */
                double sc[10];
                int tb[10];
                for (int r = 0; r < 10; r++) {
                    tb[r] = st->grp_tb[a][r];
                    sc[r] = st->grp_s[a][r] * phir[st->grp_tc[a][r]];
                }
                for (int j = 0; j < 7; j++) {
                    const double *ipmj = ipm + j * 21;
                    double acc = 0.0;
                    for (int r = 0; r < 10; r++) {
                        acc += ipmj[tb[r]] * sc[r];
                    }
                    Qk[j * 21 + a] += acc;
                }
            }
        }

        /* 3. Compute B[k][i][j] = fac_B * sum_{m=0..k} sum_{a=0..20} ip[m][i][a] * Q[k-m][j][a] */
        double *Bk = B_p + (size_t)k * 49;
        for (int j = 0; j < 7; j++) {
            for (int i = j; i < 7; i++) {
                double acc = 0.0;
                for (int m = 0; m <= k; m++) {
                    const double *ipmi = ip_p + (size_t)m * 147 + i * 21;
                    const double *Qkj  = Q_p  + (size_t)(k - m) * 147 + j * 21;
                    for (int a = 0; a < 21; a++) {
                        acc += ipmi[a] * Qkj[a];
                    }
                }
                double val = fac_B * acc;
                Bk[i * 7 + j] = val;
                Bk[j * 7 + i] = val;
            }
        }

        /* 4. invB, detB, dm19, dp19, G, invG */
        double *invBk = invB_p + (size_t)k * 49;
        double *Gk    = G_p    + (size_t)k * 49;
        double *invGk = invG_p + (size_t)k * 49;
        if (k == 0) {
            memset(invBk, 0, 49 * sizeof(double));
            memset(Gk,    0, 49 * sizeof(double));
            memset(invGk, 0, 49 * sizeof(double));
            for (int i = 0; i < 7; i++) {
                invBk[i * 7 + i] = 1.0;
                Gk[i * 7 + i]    = 1.0;
                invGk[i * 7 + i] = 1.0;
            }
            detB_p[0] = 1.0;
            dm19_p[0] = 1.0;
            dp19_p[0] = 1.0;
            tr_p[0]   = 0.0;
        } else {
            /* invB[k] = -sum_{m=1..k} B[m] @ invB[k-m] */
            memset(invBk, 0, 49 * sizeof(double));
            for (int m = 1; m <= k; m++) {
                const double *Bm = B_p + (size_t)m * 49;
                const double *iB = invB_p + (size_t)(k - m) * 49;
                for (int i = 0; i < 7; i++) {
                    for (int l = 0; l < 7; l++) {
                        double b_il = Bm[i * 7 + l];
                        for (int j = 0; j < 7; j++) {
                            invBk[i * 7 + j] -= b_il * iB[l * 7 + j];
                        }
                    }
                }
            }
            /* tr_iBBp[k] = sum_{r=1..k} r * tr(invB[k-r] @ B[r]) */
            double sk = 0.0;
            for (int r = 1; r <= k; r++) {
                const double *iB = invB_p + (size_t)(k - r) * 49;
                const double *Br = B_p + (size_t)r * 49;
                double tr_val = 0.0;
                for (int i = 0; i < 7; i++) {
                    for (int j = 0; j < 7; j++) {
                        tr_val += iB[i * 7 + j] * Br[j * 7 + i];
                    }
                }
                sk += (double)r * tr_val;
            }
            tr_p[k] = sk;
            /* detB[k] */
            double acc_d = 0.0;
            for (int m = 1; m <= k; m++) acc_d += tr_p[m] * detB_p[k - m];
            detB_p[k] = acc_d / (double)k;
            /* dm19[k] and dp19[k] */
            double acc_m = 0.0, acc_p = 0.0;
            for (int m = 1; m <= k; m++) {
                double dm = detB_p[m];
                acc_m += ((-1.0 / 9.0) * m - (k - m)) * dm * dm19_p[k - m];
                acc_p += ((+1.0 / 9.0) * m - (k - m)) * dm * dp19_p[k - m];
            }
            dm19_p[k] = acc_m / (double)k;
            dp19_p[k] = acc_p / (double)k;
            /* G[k] = sum_{m=0..k} dm19[m] * B[k-m] */
            memset(Gk, 0, 49 * sizeof(double));
            for (int m = 0; m <= k; m++) {
                double c = dm19_p[m];
                const double *Bkm = B_p + (size_t)(k - m) * 49;
                for (int u = 0; u < 49; u++) Gk[u] += c * Bkm[u];
            }
            /* invG[k] = -sum_{m=1..k} G[m] @ invG[k-m] */
            memset(invGk, 0, 49 * sizeof(double));
            for (int m = 1; m <= k; m++) {
                const double *Gm = G_p + (size_t)m * 49;
                const double *iG = invG_p + (size_t)(k - m) * 49;
                for (int i = 0; i < 7; i++) {
                    for (int l = 0; l < 7; l++) {
                        double g_il = Gm[i * 7 + l];
                        for (int j = 0; j < 7; j++) {
                            invGk[i * 7 + j] -= g_il * iG[l * 7 + j];
                        }
                    }
                }
            }
        }

        /* 5. T1[k][a,j,k2] = sum_{m=0..k} sum_i invG[m][a,i] * T[k-m][i,j,k2] */
        double *T1k = T1_p + (size_t)k * 343;
        memset(T1k, 0, 343 * sizeof(double));
        for (int m = 0; m <= k; m++) {
            const double *iGm = invG_p + (size_t)m * 49;
            const double *phir = phi_p + (size_t)(k - m) * 35;
            for (int t = 0; t < 210; t++) {
                double val = st->tmap_s[t] * phir[st->tmap_b[t]];
                int i0 = st->tmap_p0[t];
                int j0 = st->tmap_p1[t];
                int k0 = st->tmap_p2[t];
                int jk = j0 * 7 + k0;
                for (int a = 0; a < 7; a++) {
                    T1k[a * 49 + jk] += iGm[a * 7 + i0] * val;
                }
            }
        }

        /* 6. T2[k][i,a,k2] = sum_{m=0..k} sum_j invG[m][a,j] * T1[k-m][i,j,k2] */
        double *T2k = T2_p + (size_t)k * 343;
        memset(T2k, 0, 343 * sizeof(double));
        for (int m = 0; m <= k; m++) {
            const double *iGm = invG_p + (size_t)m * 49;
            const double *T1r = T1_p + (size_t)(k - m) * 343;
            for (int i = 0; i < 7; i++) {
                for (int a = 0; a < 7; a++) {
                    double *dst = T2k + i * 49 + a * 7;
                    for (int j = 0; j < 7; j++) {
                        double g_aj = iGm[a * 7 + j];
                        const double *src = T1r + i * 49 + j * 7;
                        for (int l = 0; l < 7; l++) {
                            dst[l] += g_aj * src[l];
                        }
                    }
                }
            }
        }

        /* 7. T3c[k][a_idx] = sum_{m=0..k} sum_l invG[m][c2, l] * T2[k-m][c0, c1, l] */
        double *T3ck = T3c_p + (size_t)k * 35;
        for (int a_idx = 0; a_idx < 35; a_idx++) {
            int c0 = st->comp4_c0[a_idx];
            int c1 = st->comp4_c1[a_idx];
            int c2 = st->comp4_c2[a_idx];
            int c01 = c0 * 49 + c1 * 7;
            double acc = 0.0;
            for (int m = 0; m <= k; m++) {
                const double *iGm = invG_p + (size_t)m * 49 + c2 * 7;
                const double *T2r = T2_p + (size_t)(k - m) * 343 + c01;
                for (int l = 0; l < 7; l++) {
                    acc += iGm[l] * T2r[l];
                }
            }
            T3ck[a_idx] = acc;
        }

        /* 8. th[k][a_idx] = sgn * sum_{m=0..k} dp19[m] * T3c[k-m][a_idx] */
        double *thk = th_p + (size_t)k * 35;
        double *outp = th_k_out + (size_t)p * 35;
        for (int a_idx = 0; a_idx < 35; a_idx++) {
            double acc = 0.0;
            for (int m = 0; m <= k; m++) {
                acc += dp19_p[m] * T3c_p[(size_t)(k - m) * 35 + a_idx];
            }
            double val = st->comp4_s[a_idx] * acc;
            thk[a_idx] = val;
            outp[a_idx] = val;
        }
    }
}
