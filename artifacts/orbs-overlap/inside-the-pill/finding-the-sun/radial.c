/* A round 2D scalar core and its infinitesimal m=2 perturbation. Each radial
   cell has area 2 pi r dr. Face flux at r=0 vanishes. The last face is closed
   beyond an absorbing outer annulus. The three field arrays share two times. */
#include <stddef.h>

static void advance(double *now, double *old, const double *beta, const double *invcell,
                    int n, int steps, double dr, double dt, int highest_component) {
    const double a=dt*dt/(dr*dr), b=dt*dt;
    for (int s=0; s<steps; ++s) {
        for (int component=highest_component; component>=0; --component) {
            const double *q=now+(size_t)component*n;
            double *prev=old+(size_t)component*n;
            #pragma clang loop vectorize(enable)
            for (int j=0; j<n; ++j) {
                double u=now[j], u2=u*u, v=q[j];
                double lower=j ? q[j-1] : q[j];
                double upper=(j+1<n) ? q[j+1] : q[j];
                double z=invcell[j];
                double lap=upper+lower-2*v+0.5*z*(upper-lower);
                double force;
                if (component==0) {
                    force=u*(-3.24+u2*(.30-.03*u2));
                } else {
                    lap-=4*z*z*v;
                    force=v*(-3.24+u2*(.90-.15*u2));
                }
                prev[j]+=beta[j]*(2*(v-prev[j])+a*lap+b*force);
            }
        }
        double *swap=now; now=old; old=swap;
    }
}

void radial_steps(double *now, double *old, const double *beta, const double *invcell,
                  int n, int steps, double dr, double dt) {
    advance(now,old,beta,invcell,n,steps,dr,dt,2);
}

void radial_zero_steps(double *now, double *old, const double *beta, const double *invcell,
                       int n, int steps, double dr, double dt) {
    advance(now,old,beta,invcell,n,steps,dr,dt,0);
}
