/* Cell energy in undamped interior blocks. The leapfrog step lives in round-wall/wave.c. */
#include <stddef.h>
#include <string.h>

void local_energy(const double *q, const double *previous, int nx, int x0, int y0,
                  int bx, int by, int cells, double dx, double dt, double *out) {
    const size_t stride = (size_t) nx + 2;
    memset(out, 0, (size_t)bx * by * sizeof(double));
    for (int y = 0; y < by*cells; ++y) {
        size_t row = (size_t)(y0+y+1)*stride + x0+1;
        for (int x = 0; x < bx*cells; ++x) {
            size_t i = row+x;
            double u=q[i], u2=u*u;
            double left=q[i-1]-u, right=q[i+1]-u;
            double up=q[i+stride]-u, down=q[i-stride]-u;
            double force=u*(-3.24+u2*(.30-.03*u2));
            double acceleration=(left+right+up+down)/(dx*dx)+force;
            double p=(u-previous[i])/dt+.5*dt*acceleration;
            double potential=u2*(1.62+u2*(-.075+.005*u2));
            double bonds=.25*(left*left+right*right+up*up+down*down);
            out[(y/cells)*bx+x/cells] += dx*dx*(.5*p*p+potential)+bonds;
        }
    }
}
