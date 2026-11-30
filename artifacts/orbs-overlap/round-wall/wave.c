/* Centered, second-order wave update. The first interior cell maps onto itself
   across each outside face. For y=0 in the wall runs this is the stress-free
   physical wall. Other outside faces sit behind absorbing layers. */
#include <stddef.h>
#include <string.h>

double advance(double *now, double *older, const double *relax,
               int nx, int ny, int count, double dt, double dx)
{
    const size_t stride = (size_t)nx + 2;
    const double dt2 = dt * dt, courant2 = dt2 / (dx * dx);
    double work = 0.0;
    for (int step = 0; step < count; ++step) {
        memcpy(now, now + stride, stride * sizeof(double));
        memcpy(now + (ny + 1) * stride, now + ny * stride, stride * sizeof(double));
        for (int y = 1; y <= ny; ++y) {
            double *q = now + y * stride;
            q[0] = q[1];
            q[nx + 1] = q[nx];
        }
        for (int y = 1; y <= ny; ++y) {
            const double *restrict q = now + y * stride;
            const double *restrict up = q + stride, *restrict down = q - stride;
            const double *restrict b = relax + y * stride;
            double *restrict prev = older + y * stride;
            double row_work = 0.0;
            #pragma clang loop vectorize(enable)
            for (int x = 1; x <= nx; ++x) {
                double u = q[x], u2 = u * u;
                double force = u * (-3.24 + u2 * (0.30 - 0.03 * u2));
                double stencil = q[x-1] + q[x+1] + up[x] + down[x] - 4.0*u;
                double free_jump = 2.0 * (u - prev[x]) + courant2 * stencil + dt2 * force;
                double jump = b[x] * free_jump;
                prev[x] += jump;  /* q[n+1] - q[n-1] = jump */
                /* Damping work = sigma * (jump / (2dt))^2 * dt * cell area.
                   Using jump * (undamped jump - jump) avoids a second weight. */
                double drag_jump = (1.0 - b[x]) * free_jump;
                row_work += jump * drag_jump;
            }
            work += row_work;
        }
        double *swap = now; now = older; older = swap;
    }
    return work * dx * dx / (2.0 * dt2);
}
