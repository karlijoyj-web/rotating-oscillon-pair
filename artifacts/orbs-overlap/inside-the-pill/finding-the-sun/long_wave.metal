#include <metal_stdlib>
using namespace metal;

struct Grid { int nx,ny,halfTurn; float dt2,courant2; };

inline int reflect_face(int i,int n) {
    return i < 0 ? -1-i : (i >= n ? 2*n-1-i : i);
}

inline int cell_address(int x,int y,constant Grid &g) {
    if (g.halfTurn && y < 0) { x=g.nx-1-x; y=-1-y; }
    return reflect_face(y,g.ny)*g.nx+reflect_face(x,g.nx);
}

inline float2 add_pair(float high,float low,float add,float residual) {
    float s=high+add;
    float b=s-high;
    float e=((high-(s-b))+(add-b))+(low+residual);
    float h=s+e;
    return float2(h,e-(h-s));
}

inline float4 evolve(float4 q,float4 left,float4 right,float4 below,float4 above,
                     float beta,constant Grid &g) {
    float lap=((left.x-q.x)+(right.x-q.x))+((below.x-q.x)+(above.x-q.x));
    lap+=((left.z-q.z)+(right.z-q.z))+((below.z-q.z)+(above.z-q.z));
    float u2=q.x*q.x;
    float force=q.x*(-3.24f+u2*(.30f-.03f*u2));
    float delta=beta*(g.courant2*lap+g.dt2*force)+2.f*(beta-1.f)*q.y;
    float2 jump=add_pair(q.y,q.w,delta,0);
    float2 field=add_pair(q.x,q.z,jump.x,jump.y);
    return float4(field.x,jump.x,field.y,jump.y);
}

// Four stencil steps inside each tile. The four-cell halo initially mirrors
// the true outer faces, including the inverted x on the optional symmetry cut.
kernel void advance4(device const float4 *src [[buffer(0)]], device float4 *dst [[buffer(1)]],
                     device const float *beta [[buffer(2)]],constant Grid &g [[buffer(3)]],
                     uint2 group [[threadgroup_position_in_grid]],uint tid [[thread_index_in_threadgroup]]) {
    constexpr int side=24, width=16, halo=4;
    threadgroup float4 field_a[side*side],field_b[side*side];
    threadgroup float weights[side*side];
    int ox=int(group.x)*width,oy=int(group.y)*width;
    for (int j=tid;j<side*side;j+=width*width) {
        int at=cell_address(ox+j%side-halo,oy+j/side-halo,g);
        field_a[j]=src[at]; weights[j]=beta[at];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (int k=0;k<halo;++k) {
        threadgroup float4 *a=(k%2)?field_b:field_a;
        threadgroup float4 *b=(k%2)?field_a:field_b;
        int inset=k+1,n=side-2*inset;
        for (int j=tid;j<n*n;j+=width*width) {
            int p=(inset+j/n)*side+inset+j%n;
            b[p]=evolve(a[p],a[p-1],a[p+1],a[p-side],a[p+side],weights[p],g);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    int x=ox+int(tid)%width,y=oy+int(tid)/width;
    if (x<g.nx && y<g.ny) dst[y*g.nx+x]=field_a[(int(tid)/width+halo)*side+halo+int(tid)%width];
}
