/* Cellular river models on a row-ordered grid (sim/cells.py): Murray and Paola's (1994) braided-stream rules.
 *
 * The grid's rows run downstream (along a river's axis, or outward from a delta's apex on a polar grid); water in a
 * cell goes to the three cells of the next row in proportion to slope^n, sediment flux out along each route is
 * K (Q S + C)^m, lateral sediment moves down the slope between neighbours in a row in proportion to the flux leaving
 * the cell, and the bed changes by the divergence. Cells marked as wall (z >= 1e8) take nothing. Optional wave
 * smoothing diffuses the bed near sea level (a delta's front). Mean discharge over the last 2% of the run is
 * returned in qmean.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

static double urand(unsigned *s) { *s = *s * 1664525u + 1013904223u; return (*s >> 8) * (1.0 / 16777216.0); }

void mp_run(int nr, int nc, double *z, const double *ds, const double *dn, const double *qin, double qs_in,
            int iters, double nexp, double mexp, double K, double C, double Kl, double dt, double maxdz,
            double sea, double wave_k, double sfloor, double *qmean, unsigned seed)
{
    double *Q = calloc((size_t)nr * nc, sizeof(double));
    double *Qs = calloc((size_t)nr * nc, sizeof(double));   /* sediment arriving in each cell */
    double *dz = calloc((size_t)nr * nc, sizeof(double));
    double qtot = 0;
    for (int j = 0; j < nc; j++) qtot += qin[j];
    memset(qmean, 0, sizeof(double) * nr * nc);
    int navg = 0;
    for (int it = 0; it < iters; it++) {
        memset(Q, 0, sizeof(double) * nr * nc);
        memset(Qs, 0, sizeof(double) * nr * nc);
        memset(dz, 0, sizeof(double) * nr * nc);
        for (int j = 0; j < nc; j++) { Q[j] = qin[j]; Qs[j] = qtot > 0 ? qs_in * qin[j] / qtot : 0; }
        for (int i = 0; i < nr; i++) {
            double area_i = ds[i] * dn[i];
            for (int j = 0; j < nc; j++) {
                int c = i * nc + j;
                if (z[c] >= 1e8) continue;
                double out = 0;
                if (i == nr - 1) {                                   /* the last row passes everything on */
                    if (Q[c] > 0) out = Qs[c];
                    dz[c] += (Qs[c] - out) / area_i;
                    continue;
                }
                if (Q[c] <= 0) { dz[c] += Qs[c] / area_i; continue; }
                double S[3], Sc[3], w[3], wsum = 0; int ok[3];
                int anypos = 0;
                for (int k = -1; k <= 1; k++) {
                    int jj = j + k, kk = k + 1;
                    ok[kk] = 0; S[kk] = 0; Sc[kk] = 0; w[kk] = 0;
                    if (jj < 0 || jj >= nc) continue;
                    int n2 = (i + 1) * nc + jj;
                    if (z[n2] >= 1e8) continue;
                    double d = sqrt(ds[i] * ds[i] + (k ? dn[i] * dn[i] : 0.0));
                    double zw0 = z[c] > sea ? z[c] : sea, zw1 = z[n2] > sea ? z[n2] : sea;
                    double sb = (z[c] - z[n2]) / d;                  /* bed slope */
                    double sw = (zw0 - zw1) / d;                     /* water-surface slope: flat in the sea */
                    S[kk] = z[c] < sea ? (sb > 0 ? sb * 0.2 : sb) + sw : sb;   /* routing: the plume follows the deeper bed */
                    Sc[kk] = z[c] < sea ? sw : sb;                    /* carrying: in still water only the surface slope drives */
                    ok[kk] = 1;
                    if (S[kk] > 0) anypos = 1;
                }
                for (int kk = 0; kk < 3; kk++) {
                    if (!ok[kk]) continue;
                    if (anypos) w[kk] = S[kk] > 0 ? pow(S[kk] + sfloor, nexp) : 0.0;
                    else w[kk] = pow(1.0 / (fabs(S[kk]) + sfloor), nexp);        /* all uphill: least uphill */
                    w[kk] *= 1.0 + 0.02 * (urand(&seed) - 0.5);
                    wsum += w[kk];
                }
                if (wsum <= 0) { dz[c] += Qs[c] / area_i; continue; }
                for (int kk = 0; kk < 3; kk++) {
                    if (!ok[kk] || w[kk] <= 0) continue;
                    int n2 = (i + 1) * nc + j + kk - 1;
                    double q = Q[c] * w[kk] / wsum;
                    Q[n2] += q;
                    double f = q * Sc[kk] + C;
                    double qs = f > 0 ? K * pow(f, mexp) : 0.0;
                    Qs[n2] += qs;
                    out += qs;
                }
                /* lateral transport toward the lower neighbour in the row */
                for (int k = -1; k <= 1; k += 2) {
                    int jj = j + k;
                    if (jj < 0 || jj >= nc) continue;
                    int n2 = i * nc + jj;
                    if (z[n2] >= 1e8) continue;
                    double sl = (z[c] - z[n2]) / dn[i];
                    double ql = Kl * out * sl;
                    dz[c] -= ql / area_i;
                    dz[n2] += ql / area_i;
                }
                dz[c] += (Qs[c] - out) / area_i;
            }
        }
        for (int c = 0; c < nr * nc; c++) {
            if (z[c] >= 1e8) continue;
            double d = dz[c] * dt;
            if (d > maxdz) d = maxdz;
            if (d < -maxdz) d = -maxdz;
            z[c] += d;
        }
        if (wave_k > 0) {                                            /* waves smooth the bed near sea level */
            for (int i = 1; i < nr - 1; i++)
                for (int j = 1; j < nc - 1; j++) {
                    int c = i * nc + j;
                    if (z[c] >= 1e8 || z[c] > sea + 0.3 || z[c] < sea - 3.0) continue;   /* the shoreface only */
                    double a = z[c - nc] < 1e8 ? z[c - nc] : z[c], b = z[c + nc] < 1e8 ? z[c + nc] : z[c];
                    double l = z[c - 1] < 1e8 ? z[c - 1] : z[c], r = z[c + 1] < 1e8 ? z[c + 1] : z[c];
                    dz[c] = wave_k * (a + b + l + r - 4 * z[c]);
                }
            for (int i = 1; i < nr - 1; i++)
                for (int j = 1; j < nc - 1; j++) {
                    int c = i * nc + j;
                    if (z[c] >= 1e8 || z[c] > sea + 0.3 || z[c] < sea - 3.0) continue;
                    z[c] += dz[c];
                }
        }
        if (it >= iters - (iters / 50 > 1 ? iters / 50 : 1)) {
            for (int c = 0; c < nr * nc; c++) qmean[c] += Q[c];
            navg++;
        }
    }
    if (navg) for (int c = 0; c < nr * nc; c++) qmean[c] /= navg;
    free(Q); free(Qs); free(dz);
}
