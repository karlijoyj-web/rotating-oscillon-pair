/* Same interior arithmetic as round-wall/wave.c. Independent rows run in
   parallel. Ghost cells are copied across x and read from the edge row in y. */
#include <stddef.h>

void replay(double *now, double *old, const double *relax, int nx, int ny,
            int count, double dt, double dx, int threads)
{
    const size_t stride = (size_t)nx + 2;
    const double dt2 = dt * dt, courant2 = dt2 / (dx * dx);
    #pragma omp parallel num_threads(threads)
    {
        double *current = now, *previous = old;
        for (int step = 0; step < count; ++step) {
            #pragma omp for schedule(static)
            for (int y = 1; y <= ny; ++y) {
                double *q = current + y * stride;
                const double *up = y < ny ? q + stride : q;
                const double *down = y > 1 ? q - stride : q;
                const double *b = relax + y * stride;
                double *prev = previous + y * stride;
                q[0] = q[1];
                q[nx + 1] = q[nx];
                #pragma clang loop vectorize(enable)
                for (int x = 1; x <= nx; ++x) {
                    double u = q[x], u2 = u * u;
                    double force = u * (-3.24 + u2 * (0.30 - 0.03 * u2));
                    double stencil = q[x-1] + q[x+1] + up[x] + down[x] - 4.0*u;
                    double free_jump = 2.0 * (u - prev[x]) + courant2 * stencil + dt2 * force;
                    prev[x] += b[x] * free_jump;
                }
            }
            double *swap = current; current = previous; previous = swap;
        }
    }
}
