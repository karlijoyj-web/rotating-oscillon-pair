#include <math.h>
#include <stddef.h>
#include <string.h>

/* Clockwise angular momentum is positive. The input stores the upper half of
   the inversion-symmetric physical grid, with a high/low pair for each value. */
static inline int address(int i, int j, int nx) {
    return j < 0 ? (-1-j)*nx + (nx-1-i) : j*nx + i;
}
static inline double nonlin(double q) {
    double z = q*q;
    return q*z*(.30-.03*z);
}
static inline double primitive(double q) {
    double z=q*q;
    return z*z*(-.075+.01*z);
}
static inline double rot(const double *q, int k, int w, double x, double y, double scale) {
    return (x*(q[k+w]-q[k-w])-y*(q[k+1]-q[k-1]))*scale;
}

/* Opposite points have equal stress. One half circle supplies four nested
   angular quadratures, including the original 256-point full-circle receiver. */
void rings(const float *state, const int *nodes, const double *dr, const double *da,
           int half_angles, double *out) {
    for (int ring=0; ring<2; ring++) {
        double sums[4]={0};
        for (int a=0; a<half_angles; a++) {
            int head=16*(ring*half_angles+a);
            double radial=0, angular=0;
            for (int k=head; k<head+16; k++) {
                int n=4*nodes[k];
                double q=(double)state[n]+state[n+2];
                radial+=q*dr[k]; angular+=q*da[k];
            }
            double stress=-radial*angular;
            sums[0]+=stress;
            if (a%2==0) sums[1]+=stress;
            if (a%4==0) sums[2]+=stress;
            if (a%8==0) sums[3]+=stress;
        }
        double circumference=2*acos(-1.)*(ring==0 ? 16. : 40.);
        for (int k=0;k<4;k++) out[4*ring+k]=circumference*sums[k]/(half_angles/(1<<k));
    }
}

/* For each disk return physical and skew-generator stocks, discrete outgoing
   flux, and nonlinear torque. The boundary commutators are evaluated only on
   nearest-neighbour edges crossing the mask. No fitted rate enters any sum. */
void stocks(const float *state, int nx, double dx, double dt, double *work, double *out) {
    int n=(int)ceil(40/dx), w=2*n+8, h=n+8, area=w*h, ix0=nx/2-n-4;
    double *q=work, *jump=q+area, *p=jump+area;
    double d2=dx*dx, scale=.5/dx;
    memset(out,0,12*sizeof(*out));
    for (int row=0; row<h; row++) for (int col=0; col<w; col++) {
        int k=row*w+col, s=4*address(ix0+col,row-3,nx);
        q[k]=(double)state[s]+state[s+2];
        jump[k]=(double)state[s+1]+state[s+3];
    }
    for (int row=1; row<h-1; row++) for (int col=1; col<w-1; col++) {
        int k=row*w+col;
        double u=q[k], lap=(q[k+1]-u)+(q[k-1]-u)+(q[k+w]-u)+(q[k-w]-u);
        p[k]=jump[k]/dt+.5*dt*(lap/d2-3.24*u+nonlin(u));
    }
    for (int row=3; row<3+n; row++) {
        double y=(row-3+.5)*dx;
        for (int col=4; col<4+2*n; col++) {
            double x=(ix0+col+.5-.5*nx)*dx, r2=x*x+y*y;
            if (r2>1600.) continue;
            int k=row*w+col;
            double u=q[k], ru=rot(q,k,w,x,y,scale), f=nonlin(u);
            double raw=p[k]*ru*d2, nonlinear=f*ru*d2;
            if (r2<=256.) {
                double z=u*u, left=q[k-1]-u, right=q[k+1]-u, down=q[k-w]-u, up=q[k+w]-u;
                double energy=d2*(.5*p[k]*p[k]+z*(1.62+z*(-.075+.005*z)))
                           +.25*(left*left+right*right+down*down+up*up);
                out[10]+=energy*(x*x-y*y);
                out[11]+=energy*2*x*y;
            }
            for (int ring=(r2<=256. ? 0 : 1); ring<2; ring++) {
                double radius=ring==0 ? 16. : 40.;
                double *z=out+5*ring;
                z[0]+=raw;
                z[3]+=nonlinear;
                if (r2<(radius-dx)*(radius-dx)) continue;
                const int ik[4]={1,-1,w,-w};
                const double sx[4]={dx,-dx,0,0}, sy[4]={0,0,dx,-dx};
                const double rij[4]={-y*scale,y*scale,x*scale,-x*scale};
                for (int side=0; side<4; side++) {
                    double xx=x+sx[side], yy=y+sy[side];
                    if (xx*xx+yy*yy<=radius*radius) continue;
                    int j=k+ik[side];
                    double uj=q[j], rj=rot(q,j,w,xx,yy,scale), fj=nonlin(uj);
                    z[1]-=.5*d2*rij[side]*(p[k]*uj+p[j]*u);
                    z[2]+=.5*(u*rj-uj*ru);
                    z[3]-=.5*d2*rij[side]*(f*uj+fj*u);
                    z[4]+=d2*rij[side]*(primitive(u)+primitive(uj));
                }
            }
        }
    }
    for (int i=0; i<12; i++) out[i]*=2;
    for (int i=0; i<=5; i+=5) {
        out[i+1]+=out[i];       /* skew stock = physical stock + boundary correction */
        out[i+2]-=out[i+4];    /* boundary primitive moved to the outgoing flux */
        out[i+3]-=out[i+4];    /* remaining nonlinear volume torque */
    }
}
