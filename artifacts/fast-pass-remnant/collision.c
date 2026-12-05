#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <pthread.h>

/*
 * 2+1D real scalar field oscillon binary solver (extended for unequal parents A1,w1 & A2,w2,
 * up to 6 tracked lumps, exact 4th-order Laplacian + exact Velocity-Verlet).
 * Potentials:
 *   pot=0: Monodromy alpha=1/2, V(phi) = sqrt(1 + phi^2) - 1
 *   pot=1: Monodromy alpha=1/3, V(phi) = 1.5 * ((1 + phi^2)^(1/3) - 1)
 */

static inline double V_pot(double phi, int pot) {
    double s = 1.0 + phi * phi;
    if (pot == 0) return sqrt(s) - 1.0;
    return 1.5 * (pow(s, 1.0 / 3.0) - 1.0);
}

static inline double Vp(double phi, int pot) {
    double s = 1.0 + phi * phi;
    if (pot == 0) return phi / sqrt(s);
    return phi * pow(s, -2.0 / 3.0);
}

typedef struct {
    int nr, ntau;
    double dr, dtau, T_osc, omega, E1, pk1, R_rms;
    double *phi_tab;
    double *phit_tab;
} RadialOsc;

static inline double get_even(const double *a, int i, int nr) {
    if (i < 0) return a[-1 - i];
    if (i >= nr) return 0.0;
    return a[i];
}

static void rhs_rad2d(const double *f, const double *ft, double *df, double *dft,
                      const double *r, const double *gam, int nr, double dr, int pot) {
    double inv12dr2 = 1.0 / (12.0 * dr * dr);
    double inv12dr  = 1.0 / (12.0 * dr);
    for (int i = 0; i < nr; i++) {
        double fm2 = get_even(f, i - 2, nr);
        double fm1 = get_even(f, i - 1, nr);
        double f0  = f[i];
        double fp1 = get_even(f, i + 1, nr);
        double fp2 = get_even(f, i + 2, nr);
        double d2f = (-fm2 + 16.0 * fm1 - 30.0 * f0 + 16.0 * fp1 - fp2) * inv12dr2;
        double d1f = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) * inv12dr;
        df[i]  = ft[i];
        dft[i] = d2f + d1f / r[i] - Vp(f0, pot) - gam[i] * ft[i];
    }
}

static RadialOsc relax_2d_oscillon(int pot, double A0, double w0, double t_relax) {
    RadialOsc ro;
    memset(&ro, 0, sizeof(ro));
    int nr = 1200;
    double dr = 0.05;
    double dt = 0.02;
    ro.nr = nr; ro.dr = dr;

    double *r   = calloc(nr, sizeof(double));
    double *gam = calloc(nr, sizeof(double));
    double *f   = calloc(nr, sizeof(double));
    double *ft  = calloc(nr, sizeof(double));
    double *k1f = calloc(nr, sizeof(double)), *k1t = calloc(nr, sizeof(double));
    double *k2f = calloc(nr, sizeof(double)), *k2t = calloc(nr, sizeof(double));
    double *k3f = calloc(nr, sizeof(double)), *k3t = calloc(nr, sizeof(double));
    double *k4f = calloc(nr, sizeof(double)), *k4t = calloc(nr, sizeof(double));
    double *tmpf = calloc(nr, sizeof(double)), *tmpt = calloc(nr, sizeof(double));

    for (int i = 0; i < nr; i++) {
        r[i] = (i + 0.5) * dr;
        f[i] = A0 * exp(-0.5 * (r[i] * r[i]) / (w0 * w0));
        ft[i] = 0.0;
        if (r[i] > 32.0) {
            double s = (r[i] - 32.0) / (58.0 - 32.0);
            if (s > 1.0) s = 1.0;
            gam[i] = 0.6 * s * s * s;
        }
    }

    int nsteps = (int)llround(t_relax / dt);
    int n_extra = (int)llround(60.0 / dt);

    for (int st = 0; st < nsteps; st++) {
        rhs_rad2d(f, ft, k1f, k1t, r, gam, nr, dr, pot);
        for (int i = 0; i < nr; i++) { tmpf[i] = f[i] + 0.5*dt*k1f[i]; tmpt[i] = ft[i] + 0.5*dt*k1t[i]; }
        rhs_rad2d(tmpf, tmpt, k2f, k2t, r, gam, nr, dr, pot);
        for (int i = 0; i < nr; i++) { tmpf[i] = f[i] + 0.5*dt*k2f[i]; tmpt[i] = ft[i] + 0.5*dt*k2t[i]; }
        rhs_rad2d(tmpf, tmpt, k3f, k3t, r, gam, nr, dr, pot);
        for (int i = 0; i < nr; i++) { tmpf[i] = f[i] + dt*k3f[i]; tmpt[i] = ft[i] + dt*k3t[i]; }
        rhs_rad2d(tmpf, tmpt, k4f, k4t, r, gam, nr, dr, pot);
        for (int i = 0; i < nr; i++) {
            f[i]  += (dt/6.0)*(k1f[i] + 2.0*k2f[i] + 2.0*k3f[i] + k4f[i]);
            ft[i] += (dt/6.0)*(k1t[i] + 2.0*k2t[i] + 2.0*k3t[i] + k4t[i]);
        }
    }

    int recording = 0, max_rec = 1000, nrec = 0;
    double *rec_f  = malloc((size_t)max_rec * nr * sizeof(double));
    double *rec_ft = malloc((size_t)max_rec * nr * sizeof(double));
    double prev_ft = ft[0], t_start = 0.0, t_end = 0.0;

    for (int st = 0; st < n_extra; st++) {
        rhs_rad2d(f, ft, k1f, k1t, r, gam, nr, dr, pot);
        for (int i = 0; i < nr; i++) { tmpf[i] = f[i] + 0.5*dt*k1f[i]; tmpt[i] = ft[i] + 0.5*dt*k1t[i]; }
        rhs_rad2d(tmpf, tmpt, k2f, k2t, r, gam, nr, dr, pot);
        for (int i = 0; i < nr; i++) { tmpf[i] = f[i] + 0.5*dt*k2f[i]; tmpt[i] = ft[i] + 0.5*dt*k2t[i]; }
        rhs_rad2d(tmpf, tmpt, k3f, k3t, r, gam, nr, dr, pot);
        for (int i = 0; i < nr; i++) { tmpf[i] = f[i] + dt*k3f[i]; tmpt[i] = ft[i] + dt*k3t[i]; }
        rhs_rad2d(tmpf, tmpt, k4f, k4t, r, gam, nr, dr, pot);
        for (int i = 0; i < nr; i++) {
            f[i]  += (dt/6.0)*(k1f[i] + 2.0*k2f[i] + 2.0*k3f[i] + k4f[i]);
            ft[i] += (dt/6.0)*(k1t[i] + 2.0*k2t[i] + 2.0*k3t[i] + k4t[i]);
        }
        int crossed = (prev_ft > 0.0 && ft[0] <= 0.0 && f[0] > 0.1);
        if (!recording && crossed) { recording = 1; t_start = st * dt; nrec = 0; }
        else if (recording && crossed && nrec > 50) { t_end = st * dt; break; }
        if (recording && nrec < max_rec) {
            memcpy(rec_f  + (size_t)nrec * nr, f,  nr * sizeof(double));
            memcpy(rec_ft + (size_t)nrec * nr, ft, nr * sizeof(double));
            nrec++;
        }
        prev_ft = ft[0];
    }

    ro.ntau = nrec; ro.dtau = dt;
    ro.T_osc = (t_end > t_start) ? (t_end - t_start) : (nrec * dt);
    ro.omega = 2.0 * M_PI / ro.T_osc;
    ro.phi_tab  = malloc((size_t)nrec * nr * sizeof(double));
    ro.phit_tab = malloc((size_t)nrec * nr * sizeof(double));
    memcpy(ro.phi_tab,  rec_f,  (size_t)nrec * nr * sizeof(double));
    memcpy(ro.phit_tab, rec_ft, (size_t)nrec * nr * sizeof(double));

    double E = 0.0, r2E = 0.0, pk = 0.0;
    const double *f0 = ro.phi_tab, *ft0 = ro.phit_tab;
    for (int i = 0; i < nr - 1 && r[i] < 25.0; i++) {
        double dfdr = (i == 0) ? 0.0 : ((f0[i+1] - f0[i-1]) / (2.0 * dr));
        double ed = 0.5 * ft0[i]*ft0[i] + 0.5 * dfdr*dfdr + V_pot(f0[i], pot);
        if (ed > pk) pk = ed;
        double dA = 2.0 * M_PI * r[i] * dr;
        E += ed * dA; r2E += r[i] * r[i] * ed * dA;
    }
    ro.E1 = E; ro.pk1 = pk; ro.R_rms = sqrt(r2E / (E + 1e-30));

    free(r); free(gam); free(f); free(ft);
    free(k1f); free(k1t); free(k2f); free(k2t);
    free(k3f); free(k3t); free(k4f); free(k4t);
    free(tmpf); free(tmpt); free(rec_f); free(rec_ft);
    return ro;
}

static void eval_radial(const RadialOsc *ro, double r, double tau,
                        double *phi_out, double *phit_out, double *dphidr_out) {
    if (r >= (ro->nr - 2) * ro->dr) { *phi_out = 0.0; *phit_out = 0.0; *dphidr_out = 0.0; return; }
    double T = ro->T_osc;
    double tw = fmod(tau, T);
    if (tw < 0.0) tw += T;
    double s_tau = tw / ro->dtau;
    int it0 = (int)floor(s_tau) % ro->ntau;
    int it1 = (it0 + 1) % ro->ntau;
    double wt = s_tau - floor(s_tau);

    double s_r = r / ro->dr - 0.5;
    int ir0 = (int)floor(s_r);
    double wr = s_r - ir0;
    if (ir0 < 0) { ir0 = 0; wr = 0.0; }
    int ir1 = ir0 + 1;
    if (ir1 >= ro->nr) ir1 = ro->nr - 1;

    const double *f0  = ro->phi_tab  + (size_t)it0 * ro->nr;
    const double *f1  = ro->phi_tab  + (size_t)it1 * ro->nr;
    const double *ft0 = ro->phit_tab + (size_t)it0 * ro->nr;
    const double *ft1 = ro->phit_tab + (size_t)it1 * ro->nr;

    double p0 = (1.0 - wr) * f0[ir0]  + wr * f0[ir1];
    double p1 = (1.0 - wr) * f1[ir0]  + wr * f1[ir1];
    double v0 = (1.0 - wr) * ft0[ir0] + wr * ft0[ir1];
    double v1 = (1.0 - wr) * ft1[ir0] + wr * ft1[ir1];

    *phi_out  = (1.0 - wt) * p0 + wt * p1;
    *phit_out = (1.0 - wt) * v0 + wt * v1;

    int irm = (ir0 > 0) ? (ir0 - 1) : 0;
    int irp = (ir1 + 1 < ro->nr) ? (ir1 + 1) : (ro->nr - 1);
    double dp0 = (f0[irp] - f0[irm]) / ((irp - irm) * ro->dr);
    double dp1 = (f1[irp] - f1[irm]) / ((irp - irm) * ro->dr);
    *dphidr_out = (1.0 - wt) * dp0 + wt * dp1;
}

static void add_boosted_osc(const RadialOsc *ro, double x, double y,
                            double xc, double yc, double vx, double vy, double phase_rad,
                            double *phi_acc, double *phit_acc) {
    double dx = x - xc, dy = y - yc;
    double v2 = vx*vx + vy*vy;
    double v = sqrt(v2);
    double g = 1.0 / sqrt(1.0 - v2);
    double xp, yp, tp;
    if (v > 1e-12) {
        double nx = vx / v, ny = vy / v;
        double dpar = dx * nx + dy * ny;
        double dpx = dx - dpar * nx;
        double dpy = dy - dpar * ny;
        xp = dpx + g * dpar * nx;
        yp = dpy + g * dpar * ny;
        tp = -g * v * dpar;
    } else {
        xp = dx; yp = dy; tp = 0.0;
    }
    double r = sqrt(xp*xp + yp*yp);
    double tau = tp + (phase_rad / (2.0 * M_PI)) * ro->T_osc;
    double p, pt, dpdr;
    eval_radial(ro, r, tau, &p, &pt, &dpdr);
    *phi_acc += p;
    double dphidpar = (r > 1e-12 && v > 1e-12) ? (dpdr * ((xp * (vx/v) + yp * (vy/v)) / r)) : 0.0;
    *phit_acc += g * (pt - v * dphidpar);
}

typedef struct {
    int N, pot;
    double dx, dt, L;
    double *phi, *phit, *phi_new, *gam, *edens;
    double kick_dt;
} Sim2D;

typedef struct {
    Sim2D *s;
    int j0, j1;
    double E_tot, E_origin;
} WArg;

static void *half_kick_2d(void *arg) {
    WArg *wa = (WArg *)arg;
    Sim2D *s = wa->s;
    int N = s->N, pot = s->pot;
    double inv12dx2 = 1.0 / (12.0 * s->dx * s->dx);
    double hdt = s->kick_dt;
    const double *phi = s->phi, *gam = s->gam;
    double *phit = s->phit;
    int j0 = wa->j0 < 2 ? 2 : wa->j0;
    int j1 = wa->j1 > N - 2 ? N - 2 : wa->j1;
    for (int j = j0; j < j1; j++) {
        int row = j * N;
        for (int i = 2; i < N - 2; i++) {
            int idx = row + i;
            double c = phi[idx];
            double lap = (
                -phi[idx - 2] + 16.0*phi[idx - 1] - 30.0*c + 16.0*phi[idx + 1] - phi[idx + 2]
                -phi[idx - 2*N] + 16.0*phi[idx - N] - 30.0*c + 16.0*phi[idx + N] - phi[idx + 2*N]
            ) * inv12dx2;
            double acc = lap - Vp(c, pot);
            double g = gam[idx], v = phit[idx];
            if (g > 0.0) { double h = 0.5 * g * hdt; v = ((1.0 - h) * v + hdt * acc) / (1.0 + h); }
            else { v += hdt * acc; }
            phit[idx] = v;
        }
    }
    return NULL;
}

static void *drift_2d(void *arg) {
    WArg *wa = (WArg *)arg;
    Sim2D *s = wa->s;
    int N = s->N; double dt = s->dt;
    double *phi = s->phi; const double *phit = s->phit;
    int j0 = wa->j0 < 2 ? 2 : wa->j0;
    int j1 = wa->j1 > N - 2 ? N - 2 : wa->j1;
    for (int j = j0; j < j1; j++) {
        int row = j * N;
        for (int i = 2; i < N - 2; i++) phi[row + i] += dt * phit[row + i];
    }
    return NULL;
}

static void *step_2d(void *arg) {
    WArg *wa = (WArg *)arg;
    Sim2D *s = wa->s;
    int N = s->N, pot = s->pot;
    double inv12dx2 = 1.0 / (12.0 * s->dx * s->dx);
    double dt = s->dt;
    const double *phi = s->phi, *gam = s->gam;
    double *phit = s->phit, *pnew = s->phi_new;
    int j0 = wa->j0 < 2 ? 2 : wa->j0;
    int j1 = wa->j1 > N - 2 ? N - 2 : wa->j1;
    for (int j = j0; j < j1; j++) {
        int row = j * N;
        for (int i = 2; i < N - 2; i++) {
            int idx = row + i;
            double c = phi[idx];
            double lap = (
                -phi[idx - 2] + 16.0*phi[idx - 1] - 30.0*c + 16.0*phi[idx + 1] - phi[idx + 2]
                -phi[idx - 2*N] + 16.0*phi[idx - N] - 30.0*c + 16.0*phi[idx + N] - phi[idx + 2*N]
            ) * inv12dx2;
            double acc = lap - Vp(c, pot);
            double g = gam[idx], v = phit[idx];
            if (g > 0.0) { double h = 0.5 * g * dt; v = ((1.0 - h) * v + dt * acc) / (1.0 + h); }
            else { v += dt * acc; }
            phit[idx] = v;
            pnew[idx] = c + dt * v;
        }
    }
    return NULL;
}

static void *edens_2d(void *arg) {
    WArg *wa = (WArg *)arg;
    Sim2D *s = wa->s;
    int N = s->N, pot = s->pot;
    double dx = s->dx, halfN = 0.5 * N, dA = dx * dx, inv2dx = 1.0 / (2.0 * dx);
    const double *phi = s->phi, *phit = s->phit;
    double *ed = s->edens;
    double Etot = 0.0, Eorg = 0.0;
    int j0 = wa->j0 < 1 ? 1 : wa->j0;
    int j1 = wa->j1 > N - 1 ? N - 1 : wa->j1;
    for (int j = j0; j < j1; j++) {
        double y = (j + 0.5 - halfN) * dx;
        int row = j * N;
        for (int i = 1; i < N - 1; i++) {
            double x = (i + 0.5 - halfN) * dx;
            int idx = row + i;
            double dpx = (phi[idx + 1] - phi[idx - 1]) * inv2dx;
            double dpy = (phi[idx + N] - phi[idx - N]) * inv2dx;
            double v = phit[idx];
            double e = 0.5 * v * v + 0.5 * (dpx*dpx + dpy*dpy) + V_pot(phi[idx], pot);
            ed[idx] = e;
            Etot += e * dA;
            if (x*x + y*y <= 3.5*3.5) Eorg += e * dA;
        }
    }
    wa->E_tot = Etot; wa->E_origin = Eorg;
    return NULL;
}

typedef struct { double x, y, E, pk; } Lump;

static int find_lumps(const Sim2D *s, double pk_thresh, Lump out[6]) {
    int N = s->N;
    double dx = s->dx, halfN = 0.5 * N, dA = dx * dx;
    const double *ed = s->edens;
    int r_int = (int)ceil(3.5 / dx);
    double R_active = 0.75 * 0.5 * s->L;
    int cap = 1024, cnt = 0;
    Lump *cands = malloc(cap * sizeof(Lump));
    for (int j = 2; j < N - 2; j++) {
        double y = (j + 0.5 - halfN) * dx;
        for (int i = 2; i < N - 2; i++) {
            double x = (i + 0.5 - halfN) * dx;
            if (x*x + y*y > R_active * R_active) continue;
            double val = ed[j * N + i];
            if (val < pk_thresh) continue;
            int ismax = 1;
            for (int dj = -2; dj <= 2 && ismax; dj++) {
                for (int di = -2; di <= 2; di++) {
                    if (di == 0 && dj == 0) continue;
                    if (ed[(j + dj) * N + (i + di)] > val) { ismax = 0; break; }
                }
            }
            if (ismax && cnt < cap) {
                cands[cnt].x = x; cands[cnt].y = y; cands[cnt].pk = val; cands[cnt].E = 0.0;
                cnt++;
            }
        }
    }
    for (int a = 0; a < cnt; a++) {
        for (int b = a + 1; b < cnt; b++) {
            if (cands[b].pk > cands[a].pk) { Lump tmp = cands[a]; cands[a] = cands[b]; cands[b] = tmp; }
        }
    }
    int nfound = 0;
    for (int a = 0; a < cnt && nfound < 6; a++) {
        int ok = 1;
        for (int k = 0; k < nfound; k++) {
            if (hypot(cands[a].x - out[k].x, cands[a].y - out[k].y) < 4.0) { ok = 0; break; }
        }
        if (ok) {
            int ic = (int)floor(cands[a].x / dx + halfN);
            int jc = (int)floor(cands[a].y / dx + halfN);
            double Esum = 0.0, xs = 0.0, ys = 0.0;
            for (int dj = -r_int; dj <= r_int; dj++) {
                int jj = jc + dj; if (jj < 1 || jj >= N - 1) continue;
                double yy = (jj + 0.5 - halfN) * dx;
                for (int di = -r_int; di <= r_int; di++) {
                    int ii = ic + di; if (ii < 1 || ii >= N - 1) continue;
                    double xx = (ii + 0.5 - halfN) * dx;
                    if ((xx - cands[a].x)*(xx - cands[a].x) + (yy - cands[a].y)*(yy - cands[a].y) <= 3.5*3.5) {
                        double e = ed[jj * N + ii];
                        Esum += e * dA; xs += xx * e * dA; ys += yy * e * dA;
                    }
                }
            }
            out[nfound].x = (Esum > 1e-12) ? (xs / Esum) : cands[a].x;
            out[nfound].y = (Esum > 1e-12) ? (ys / Esum) : cands[a].y;
            out[nfound].E = Esum; out[nfound].pk = cands[a].pk;
            nfound++;
        }
    }
    /* Sort final lumps by integrated energy descending so E1 >= E2 >= E3 >= E4 */
    for (int a = 0; a < nfound; a++) {
        for (int b = a + 1; b < nfound; b++) {
            if (out[b].E > out[a].E) { Lump tmp = out[a]; out[a] = out[b]; out[b] = tmp; }
        }
    }
    free(cands);
    return nfound;
}

static void write_center(FILE *out, const Sim2D *sim, double t) {
    if (!out) return;
    int n=sim->N, a=(n/2-1)*n+n/2-1;
    double center=.25*(sim->phi[a]+sim->phi[a+1]+sim->phi[a+n]+sim->phi[a+n+1]);
    fprintf(out,"%.6f,%.12g\n",t,center);
}

int main(int argc, char **argv) {
    /* Usage: osc2d_khachapuri pot A1 w1 A2 w2 N L dt T D0 b_imp vr vt phase_deg single out_csv snap_prefix snap_dt nthreads */
    if (argc < 19) {
        fprintf(stderr, "Usage: %s pot A1 w1 A2 w2 N L dt T D0 b_imp vr vt phase_deg single out_csv snap_prefix snap_dt nthreads\n", argv[0]);
        return 1;
    }
    int pot       = atoi(argv[1]);
    double A1     = atof(argv[2]);
    double w1     = atof(argv[3]);
    double A2     = atof(argv[4]);
    double w2     = atof(argv[5]);
    int N         = atoi(argv[6]);
    double L      = atof(argv[7]);
    double dt     = atof(argv[8]);
    double T      = atof(argv[9]);
    double D0     = atof(argv[10]);
    double b_imp  = atof(argv[11]); /* y offset: osc1 at (+D0/2, +b/2), osc2 at (-D0/2, -b/2) */
    double vr     = atof(argv[12]); /* inward x speed of each (symmetric if equal, CoM scaled if unequal) */
    double vt     = atof(argv[13]); /* transverse y speed */
    double ph_deg = atof(argv[14]);
    int single    = atoi(argv[15]);
    const char *out_csv = argv[16];
    const char *snap_prefix = argv[17];
    double snap_dt = atof(argv[18]);
    int nthreads  = (argc > 19) ? atoi(argv[19]) : 4;
    if (nthreads < 1) nthreads = 1;

    RadialOsc ro1 = relax_2d_oscillon(pot, A1, w1, 500.0);
    int same = (fabs(A1 - A2) < 1e-9 && fabs(w1 - w2) < 1e-9);
    RadialOsc ro2 = same ? ro1 : relax_2d_oscillon(pot, A2, w2, 500.0);

    double E_small = (ro1.E1 < ro2.E1) ? ro1.E1 : ro2.E1;
    double pk_small = (ro1.pk1 < ro2.pk1) ? ro1.pk1 : ro2.pk1;

    Sim2D sim;
    sim.N = N; sim.pot = pot; sim.L = L; sim.dx = L / N; sim.dt = dt;
    size_t NN = (size_t)N * N;
    sim.phi     = calloc(NN, sizeof(double));
    sim.phit    = calloc(NN, sizeof(double));
    sim.phi_new = calloc(NN, sizeof(double));
    sim.gam     = calloc(NN, sizeof(double));
    sim.edens   = calloc(NN, sizeof(double));

    double halfN = 0.5 * N, dx = sim.dx;
    double R_sp = 0.78 * 0.5 * L, R_max = 0.98 * 0.5 * L;
    double ph_rad = ph_deg * M_PI / 180.0;

    /* Position & velocity: center-of-energy balanced if unequal */
    double Mtot = ro1.E1 + ro2.E1;
    double f1 = ro2.E1 / Mtot; /* smaller fraction for heavier osc1 */
    double f2 = ro1.E1 / Mtot;
    double x1 = +f1 * D0, y1 = +f1 * b_imp;
    double x2 = -f2 * D0, y2 = -f2 * b_imp;
    double vrel_x = 2.0 * vr, vrel_y = 2.0 * vt;
    double vx1 = -f1 * vrel_x, vy1 = +f1 * vrel_y;
    double vx2 = +f2 * vrel_x, vy2 = -f2 * vrel_y;
    /* Cap speeds safely below c */
    double sp1 = hypot(vx1, vy1), sp2 = hypot(vx2, vy2);
    if (sp1 > 0.92) { vx1 *= 0.92/sp1; vy1 *= 0.92/sp1; }
    if (sp2 > 0.92) { vx2 *= 0.92/sp2; vy2 *= 0.92/sp2; }

    for (int j = 0; j < N; j++) {
        double y = (j + 0.5 - halfN) * dx;
        for (int i = 0; i < N; i++) {
            double x = (i + 0.5 - halfN) * dx;
            int idx = j * N + i;
            double r = hypot(x, y);
            if (r > R_sp) {
                double s = (r - R_sp) / (R_max - R_sp);
                if (s > 1.0) s = 1.0;
                sim.gam[idx] = 0.5 * s * s * s;
            }
            double p = 0.0, pt = 0.0;
            if (single == 1) {
                add_boosted_osc(&ro1, x, y, 0.0, 0.0, 0.0, 0.0, 0.0, &p, &pt);
            } else if (single == 2) {
                add_boosted_osc(&ro2, x, y, 0.0, 0.0, 0.0, 0.0, 0.0, &p, &pt);
            } else {
                add_boosted_osc(&ro1, x, y, x1, y1, vx1, vy1, 0.0,    &p, &pt);
                add_boosted_osc(&ro2, x, y, x2, y2, vx2, vy2, ph_rad, &p, &pt);
            }
            sim.phi[idx]  = p;
            sim.phit[idx] = pt;
        }
    }

    pthread_t *ths = malloc(nthreads * sizeof(pthread_t));
    WArg *wa       = malloc(nthreads * sizeof(WArg));
    for (int t = 0; t < nthreads; t++) {
        wa[t].s = &sim;
        wa[t].j0 = (t * N) / nthreads;
        wa[t].j1 = ((t + 1) * N) / nthreads;
    }

    FILE *fout = fopen(out_csv, "w");
    FILE *center_out = argc > 20 ? fopen(argv[20], "wx") : NULL;
    if (argc > 20 && !center_out) { perror(argv[20]); return 2; }
    if (center_out) fputs("t,phi_at_center\n", center_out);
    fprintf(fout, "# pot=%d A1=%.3f w1=%.3f A2=%.3f w2=%.3f N=%d L=%.1f dt=%.4f D0=%.2f b=%.2f vr=%.4f vt=%.4f ph=%.1f single=%d E1_ref=%.4f E2_ref=%.4f pk1_ref=%.4f pk2_ref=%.4f\n",
            pot, A1, w1, A2, w2, N, L, dt, D0, b_imp, vr, vt, ph_deg, single, ro1.E1, ro2.E1, ro1.pk1, ro2.pk1);
    fprintf(fout, "t,E_tot,E_origin,n_lumps,x1,y1,E1,pk1,x2,y2,E2,pk2,x3,y3,E3,pk3,x4,y4,E4,pk4\n");

    long nsteps = (long)llround(T / dt);
    long diag_every = (long)llround(2.0 / dt);
    if (diag_every < 1) diag_every = 1;
    long nblocks = nsteps / diag_every;
    int save_snaps = (strcmp(snap_prefix, "none") != 0 && snap_dt > 0.0);
    int snap_idx = 0;
    double next_snap = 0.0;
    double pk_thresh = 0.06 * pk_small;

    for (long blk = 0; blk <= nblocks; blk++) {
        double tnow = blk * diag_every * dt;
        write_center(center_out,&sim,tnow);
        for (int t = 0; t < nthreads; t++) pthread_create(&ths[t], NULL, edens_2d, &wa[t]);
        double Etot = 0.0, Eorg = 0.0;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(ths[t], NULL);
            Etot += wa[t].E_tot; Eorg += wa[t].E_origin;
        }
        Lump lumps[6];
        memset(lumps, 0, sizeof(lumps));
        int nl = find_lumps(&sim, pk_thresh, lumps);
        /* Count only lumps with E >= 0.03 * E_small for cleaner reporting, still dump top 4 */
        int nsig = 0;
        for (int k = 0; k < nl; k++) {
            if (lumps[k].E >= 0.03 * E_small) nsig++;
        }
        fprintf(fout, "%.2f,%.4f,%.4f,%d,%.3f,%.3f,%.4f,%.4f,%.3f,%.3f,%.4f,%.4f,%.3f,%.3f,%.4f,%.4f,%.3f,%.3f,%.4f,%.4f\n",
                tnow, Etot, Eorg, nsig,
                lumps[0].x, lumps[0].y, lumps[0].E, lumps[0].pk,
                lumps[1].x, lumps[1].y, lumps[1].E, lumps[1].pk,
                lumps[2].x, lumps[2].y, lumps[2].E, lumps[2].pk,
                lumps[3].x, lumps[3].y, lumps[3].E, lumps[3].pk);

        if (save_snaps && tnow + 1e-6 >= next_snap) {
            char spath[512];
            snprintf(spath, sizeof(spath), "%s_f%04d.bin", snap_prefix, snap_idx++);
            FILE *fs = fopen(spath, "wb");
            fwrite(&N, sizeof(int), 1, fs);
            fwrite(&L, sizeof(double), 1, fs);
            fwrite(&tnow, sizeof(double), 1, fs);
            float *ebuf = malloc(NN * sizeof(float));
            for (size_t k = 0; k < NN; k++) ebuf[k] = (float)sim.edens[k];
            fwrite(ebuf, sizeof(float), NN, fs);
            fclose(fs); free(ebuf);
            next_snap += snap_dt;
        }

        if (blk == nblocks) break;

        sim.kick_dt = 0.5 * dt;
        for (int t = 0; t < nthreads; t++) pthread_create(&ths[t], NULL, half_kick_2d, &wa[t]);
        for (int t = 0; t < nthreads; t++) pthread_join(ths[t], NULL);
        for (int t = 0; t < nthreads; t++) pthread_create(&ths[t], NULL, drift_2d, &wa[t]);
        for (int t = 0; t < nthreads; t++) pthread_join(ths[t], NULL);

        for (long m = 1; m < diag_every; m++) {
            if (m % 3 == 0) write_center(center_out,&sim,tnow+m*dt);
            for (int t = 0; t < nthreads; t++) pthread_create(&ths[t], NULL, step_2d, &wa[t]);
            for (int t = 0; t < nthreads; t++) pthread_join(ths[t], NULL);
            double *tmp = sim.phi; sim.phi = sim.phi_new; sim.phi_new = tmp;
        }

        sim.kick_dt = 0.5 * dt;
        for (int t = 0; t < nthreads; t++) pthread_create(&ths[t], NULL, half_kick_2d, &wa[t]);
        for (int t = 0; t < nthreads; t++) pthread_join(ths[t], NULL);
    }

    fclose(fout);
    if (center_out) fclose(center_out);
    free(sim.phi); free(sim.phit); free(sim.phi_new); free(sim.gam); free(sim.edens);
    free(ro1.phi_tab); free(ro1.phit_tab);
    if (!same) { free(ro2.phi_tab); free(ro2.phit_tab); }
    free(ths); free(wa);
    return 0;
}
