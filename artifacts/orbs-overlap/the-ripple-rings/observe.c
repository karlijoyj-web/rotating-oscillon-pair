/* Passive sampling. No writes to either evolution buffer. Cubic interpolation
   of node-centered fields and an independent centered-gradient flux check. */
#include <stddef.h>

void observe(const double *q, const double *old, int stride, int count,
             const int *base, const double *weights, const double *trig,
             double dx, double dt, double *out) {
    for (int j=0; j<count; ++j) {
        const double *w=weights+16*j;
        double u=0, p=0, gx=0, gy=0, cx=0, cy=0;
        for (int a=0; a<4; ++a) {
            for (int b=0; b<4; ++b) {
                size_t id=base[j]+a*stride+b;
                double v=q[id], v2=v*v, wx=w[b], wy=w[4+a], ww=wx*wy;
                double lap=(q[id-1]+q[id+1]+q[id-stride]+q[id+stride]-4*v)/(dx*dx);
                double f=v*(-3.24+v2*(0.30-0.03*v2));
                u+=ww*v;
                p+=ww*((v-old[id])/dt+0.5*dt*(lap+f));
                gx+=w[8+b]*wy*v/dx;
                gy+=wx*w[12+a]*v/dx;
                cx+=ww*(q[id+1]-q[id-1])/(2*dx);
                cy+=ww*(q[id+stride]-q[id-stride])/(2*dx);
            }
        }
        double co=trig[3*j], si=trig[3*j+1], radius=trig[3*j+2];
        double *row=out+6*j;
        row[0]=u; row[1]=co*gx+si*gy; row[2]=p;
        row[3]=radius*(-si*gx+co*gy);
        row[4]=co*cx+si*cy; row[5]=radius*(-si*cx+co*cy);
    }
}
