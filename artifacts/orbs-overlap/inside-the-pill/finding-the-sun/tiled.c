/* Same double-precision stencil as replay.c. A tile evolves a shrinking halo
   in cache before its interior is copied out. Real boundary cells keep their
   Neumann neighbors at every single time step. */
#include <stddef.h>
#include <string.h>
#include <omp.h>

enum { W=96, H=40, DEPTH=10, SW=W+2*DEPTH+2, SH=H+2*DEPTH };
static int min_i(int x,int y){return x<y?x:y;}
static int max_i(int x,int y){return x>y?x:y;}

void tiled(double *now,double *old,double *scratch_q,double *scratch_p,const double *relax,
           int nx,int ny,int count,double dt,double dx,int threads) {
    int line=nx+2, tiles_x=(nx+W-1)/W, tiles_y=(ny+H-1)/H;
    double dt2=dt*dt,courant2=dt2/(dx*dx);
    #pragma omp parallel num_threads(threads)
    {
        double qa[SH*SW],pa[SH*SW],beta[SH*SW];
        double *src=now,*src_old=old,*dest=scratch_q,*dest_old=scratch_p;
        for (int before=0;before<count;before+=DEPTH) {
            int depth=min_i(DEPTH,count-before);
            #pragma omp for schedule(guided,2)
            for (int tile=0;tile<tiles_x*tiles_y;++tile) {
                int x0=(tile%tiles_x)*W,y0=(tile/tiles_x)*H;
                int x1=min_i(x0+W,nx),y1=min_i(y0+H,ny);
                int bx=max_i(0,x0-depth),by=max_i(0,y0-depth);
                int end_x=min_i(nx,x1+depth),end_y=min_i(ny,y1+depth);
                size_t row_bytes=(end_x-bx)*sizeof(double);
                for (int y=by;y<end_y;++y) {
                    size_t a=(y-by)*SW+1, b=(size_t)(y+1)*line+bx+1;
                    memcpy(qa+a,src+b,row_bytes); memcpy(pa+a,src_old+b,row_bytes);
                    memcpy(beta+a,relax+b,row_bytes);
                }
                double *current=qa,*previous=pa;
                for(int step=1;step<=depth;++step) {
                    int margin=depth-step;
                    int left=max_i(0,x0-margin),right=min_i(nx,x1+margin);
                    for (int y=max_i(0,y0-margin);y<min_i(ny,y1+margin);++y) {
                        int a=(y-by)*SW+1+left-bx;
                        double *restrict q=current+a, *restrict prev=previous+a;
                        const double *up=y<ny-1?q+SW:q, *down=y>0?q-SW:q;
                        if(left==0) q[-1]=q[0];
                        if(right==nx) q[right-left]=q[right-left-1];
                        #pragma clang loop vectorize(enable)
                        for(int x=0;x<right-left;++x) {
                            double u=q[x],u2=u*u;
                            double force=u*(-3.24+u2*(.30-.03*u2));
                            double stencil=q[x-1]+q[x+1]+up[x]+down[x]-4.0*u;
                            double free_jump=2.0*(u-prev[x])+courant2*stencil+dt2*force;
                            prev[x]+=beta[a+x]*free_jump;
                        }
                    }
                    double *swap=current;current=previous;previous=swap;
                }
                for(int y=y0;y<y1;++y) {
                    size_t a=(y-by)*SW+1+x0-bx,b=(size_t)(y+1)*line+x0+1;
                    memcpy(dest+b,current+a,(x1-x0)*sizeof(double));
                    memcpy(dest_old+b,previous+a,(x1-x0)*sizeof(double));
                }
            }
            double *swap=src;src=dest;dest=swap;
            swap=src_old;src_old=dest_old;dest_old=swap;
        }
    }
    if(((count+DEPTH-1)/DEPTH)%2) {
        for(int y=1;y<=ny;++y) {
            size_t start=(size_t)y*line+1;
            memcpy(now+start,scratch_q+start,nx*sizeof(double));
            memcpy(old+start,scratch_p+start,nx*sizeof(double));
        }
    }
}
