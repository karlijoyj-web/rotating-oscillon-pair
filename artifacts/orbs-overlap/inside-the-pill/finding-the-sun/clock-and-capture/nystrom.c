/* Full-plane double precision, isotropic nine-point Laplacian and fourth-order
   Runge-Kutta-Nystrom stepping. Each array has a one-cell Neumann ghost rim. */
#include <stddef.h>
#include <omp.h>

static void ghosts(double *u, int nx, int ny) {
    const int pitch=nx+2;
    #pragma omp for
    for (int j=1; j<=ny; ++j) {
        u[j*pitch]=u[j*pitch+1];
        u[j*pitch+nx+1]=u[j*pitch+nx];
    }
    #pragma omp for
    for (int i=0; i<pitch; ++i) {
        u[i]=u[pitch+i];
        u[(ny+1)*pitch+i]=u[ny*pitch+i];
    }
}

static inline double acceleration(const double *u, size_t k, int pitch, double factor) {
    const double q=u[k], q2=q*q;
    const double axes=(u[k-1]-q)+(u[k+1]-q)+(u[k-pitch]-q)+(u[k+pitch]-q);
    const double corners=(u[k-pitch-1]-q)+(u[k-pitch+1]-q)+(u[k+pitch-1]-q)+(u[k+pitch+1]-q);
    return factor*(4*axes+corners) + q*(-3.24+q2*(0.30-0.03*q2));
}

void advance(double *restrict u, double *restrict v, const double *restrict damping,
             double *restrict a, double *restrict b, double *restrict half,
             double *restrict end, int nx, int ny, double dx, double dt, int steps, int threads) {
    const int pitch=nx+2;
    const double factor=1/(6*dx*dx), dt2=dt*dt;
    #pragma omp parallel num_threads(threads)
    {
        for (int step=0; step<steps; ++step) {
            ghosts(u,nx,ny);
            #pragma omp for
            for (int j=1; j<=ny; ++j) {
                #pragma omp simd
                for (int i=1; i<=nx; ++i) {
                    size_t k=(size_t)j*pitch+i;
                    v[k]*=damping[k];
                    a[k]=acceleration(u,k,pitch,factor);
                    half[k]=u[k]+(dt/2)*v[k]+(dt2/8)*a[k];
                }
            }
            ghosts(half,nx,ny);
            #pragma omp for
            for (int j=1; j<=ny; ++j) {
                #pragma omp simd
                for (int i=1; i<=nx; ++i) {
                    size_t k=(size_t)j*pitch+i;
                    b[k]=acceleration(half,k,pitch,factor);
                    end[k]=u[k]+dt*v[k]+(dt2/2)*b[k];
                }
            }
            ghosts(end,nx,ny);
            #pragma omp for
            for (int j=1; j<=ny; ++j) {
                #pragma omp simd
                for (int i=1; i<=nx; ++i) {
                    size_t k=(size_t)j*pitch+i;
                    double c=acceleration(end,k,pitch,factor);
                    u[k]+=dt*v[k]+(dt2/6)*(a[k]+2*b[k]);
                    v[k]=(v[k]+(dt/6)*(a[k]+4*b[k]+c))*damping[k];
                }
            }
        }
    }
}
