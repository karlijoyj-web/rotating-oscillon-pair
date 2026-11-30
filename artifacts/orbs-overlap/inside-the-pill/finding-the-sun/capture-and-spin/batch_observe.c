#include <math.h>
#include <stddef.h>
#include <string.h>

/* The four Metal components store high/low parts of q and its time increment. */
static double value(const float *v, int i) {
    return (double)v[4*i] + v[4*i+2];
}

void observe(const float *v, const float *beta, int nx, int ny, double dx,
             double dt, double *energy, double *px, double *py, double *out) {
    double hist[2400] = {0};
    memset(out, 0, 15*sizeof *out);
    for (int j=0; j<ny; ++j) {
        double y=(j+0.5-ny*0.5)*dx;
        for (int i=0; i<nx; ++i) {
            int k=j*nx+i;
            double x=(i+0.5-nx*0.5)*dx, q=value(v,k), u=q*q;
            double left=value(v,k-(i>0))-q, right=value(v,k+(i+1<nx))-q;
            double down=value(v,k-nx*(j>0))-q, up=value(v,k+nx*(j+1<ny))-q;
            double acc=(left+right+down+up)/(dx*dx)+q*(-3.24+u*(0.30-0.03*u));
            double p=beta[k]*(((double)v[4*k+1]+v[4*k+3])/dt+0.5*dt*acc);
            double pot=u*(1.62+u*(-0.075+0.005*u));
            energy[k]=dx*dx*(0.5*p*p+pot)+0.25*(left*left+right*right+up*up+down*down);
            px[k]=-0.5*dx*p*(right-left);
            py[k]=-0.5*dx*p*(up-down);
            double spin=x*py[k]-y*px[k];
            out[0]+=energy[k]; out[1]+=spin;
            out[2]+=x*energy[k]; out[3]+=y*energy[k];
            double r2=x*x+y*y;
            if (r2<=256) { out[4]+=energy[k]; out[5]+=spin; }
            if (r2>576) out[6]+=energy[k];
        }
    }
    out[2]/=out[0]; out[3]/=out[0];
    for (int j=0; j<ny; ++j) {
        double y=(j+0.5-ny*0.5)*dx-out[3];
        for (int i=0; i<nx; ++i) {
            int k=j*nx+i;
            double x=(i+0.5-nx*0.5)*dx-out[2], r2=x*x+y*y;
            int shell=(int)(sqrt(r2)/0.1);
            if (shell>=2400) shell=2399;
            hist[shell]+=energy[k];
            if (r2>256) continue;
            out[7]+=energy[k]; out[8]+=x*py[k]-y*px[k];
            out[9]+=energy[k]*(x*x-y*y); out[10]+=energy[k]*2*x*y;
            out[11]+=energy[k]*r2;
            out[13]+=px[k]; out[14]+=py[k];
        }
    }
    double enclosed=0;
    for (int k=0; k<2400; ++k) {
        enclosed+=hist[k];
        if (enclosed>=0.80*out[0]) { out[12]=(k+1)*0.1; break; }
    }
}
