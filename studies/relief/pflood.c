// Priority-flood with epsilon (Barnes, Lehman and Mulla 2014): the lowest surface at or above z, with every cell strictly
// higher than the neighbour it drains to, so that steepest descent from anywhere reaches an outlet. Outlets (the sea and the
// raster edge) seed the flood. eps is the rise per metre of path across a filled hollow.
#include <stdlib.h>
#include <math.h>
typedef struct { double s; int i; } Node;
static void push(Node *hp, int *n, Node v){ int k=(*n)++; while(k>0){int p=(k-1)/2; if(hp[p].s<=v.s)break; hp[k]=hp[p]; k=p;} hp[k]=v; }
static Node pop(Node *hp, int *n){ Node top=hp[0]; Node v=hp[--(*n)]; int k=0; for(;;){int c=2*k+1; if(c>=*n)break; if(c+1<*n && hp[c+1].s<hp[c].s)c++; if(hp[c].s>=v.s)break; hp[k]=hp[c]; k=c;} hp[k]=v; return top; }
void pflood(double *z, const unsigned char *outlet, int nx, int ny, double dx, double eps){
    int N=nx*ny; char *done=calloc(N,1); Node *hp=malloc((N+8)*sizeof(Node)); int hn=0;
    static const int ox[8]={1,1,0,-1,-1,-1,0,1}, oy[8]={0,1,1,1,0,-1,-1,-1};
    for(int i=0;i<N;i++) if(outlet[i]){ done[i]=1; push(hp,&hn,(Node){z[i],i}); }
    while(hn>0){ Node c=pop(hp,&hn); int i=c.i, cx=i%nx, cy=i/nx;
        for(int k=0;k<8;k++){ int x=cx+ox[k], y=cy+oy[k]; if(x<0||y<0||x>=nx||y>=ny)continue; int j=y*nx+x; if(done[j])continue;
            double d=(k&1)?1.41421356*dx:dx, lo=z[i]+eps*d; if(z[j]<lo) z[j]=lo; done[j]=1; push(hp,&hn,(Node){z[j],j}); } }
    free(done); free(hp);
}
