#include <math.h>
#include <stddef.h>
#include <string.h>

/* The integrator stores the field and its backward increment as high/low pairs. */
static inline double field(const float *state, int k) {
    return (double)state[4*k] + state[4*k+2];
}

static inline double cell(const float *state, const float *beta, int nx, int ny,
                          int i, int j, double dx, double dt, double *px, double *py) {
    int k=j*nx+i;
    double q=field(state,k);
    double l=field(state,k-(i>0))-q, r=field(state,k+(i+1<nx))-q;
    double b=field(state,k-nx*(j>0))-q, t=field(state,k+nx*(j+1<ny))-q;
    double q2=q*q, a=(l+r+b+t)/(dx*dx)+q*(-3.24+q2*(.30-.03*q2));
    double p=beta[k]*(((double)state[4*k+1]+state[4*k+3])/dt+.5*dt*a);
    *px=-.5*dx*p*(r-l);
    *py=-.5*dx*p*(t-b);
    return dx*dx*(.5*p*p + q2*(1.62+q2*(-.075+.005*q2)))+.25*(l*l+r*r+b*b+t*t);
}

void box_map(const float *state, const float *beta, int nx, int ny, double dx,
             double dt, int block, double *map, double *sums) {
    int width=nx/block;
    double xstrip=.5*nx*dx-12, ystrip=.5*ny*dx-16;
    memset(map,0,(size_t)width*(ny/block)*sizeof(*map));
    memset(sums,0,4*sizeof(*sums));
    for (int j=0; j<ny; ++j) {
        double y=(j+.5-.5*ny)*dx;
        for (int i=0; i<nx; ++i) {
            double x=(i+.5-.5*nx)*dx, r2=x*x+y*y, px,py;
            double e=cell(state,beta,nx,ny,i,j,dx,dt,&px,&py);
            map[(j/block)*width+i/block]+=e;
            sums[0]+=e;
            if (r2<=16*16) sums[1]+=e;
            if (r2>24*24) sums[2]+=e;
            if (fabs(x)>xstrip || fabs(y)>ystrip) sums[3]+=e;
        }
    }
}

void core_moments(const float *state, const float *beta, int nx, int ny,
                  double dx, double dt, double *out) {
    int half=(int)ceil(16/dx);
    memset(out,0,6*sizeof(*out));
    for (int j=ny/2-half; j<ny/2+half; ++j) {
        double y=(j+.5-.5*ny)*dx;
        for (int i=nx/2-half; i<nx/2+half; ++i) {
            double x=(i+.5-.5*nx)*dx, r2=x*x+y*y, px,py;
            if (r2>16*16) continue;
            double e=cell(state,beta,nx,ny,i,j,dx,dt,&px,&py);
            out[0]+=e;
            out[1]+=x*py-y*px;
            out[2]+=e*(x*x-y*y);
            out[3]+=e*2*x*y;
            out[4]+=e*r2;
            if (fabs(x)<dx && fabs(y)<dx) out[5]+=.25*field(state,j*nx+i);
        }
    }
}
