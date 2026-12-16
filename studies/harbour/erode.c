// Detachment-limited river incision with lakes.
// Each step: flood-fill from the sea edge (priority-flood) to get a water surface, a drainage tree and
// a processing order; accumulate drainage area; lower the water surface with the implicit stream-power
// law; cut the bed wherever the new surface falls below it. Lakes persist until their outlet is cut down.
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct { double s; int i; } Node;
static void push(Node *hp, int *n, Node v){ int k=(*n)++; while(k>0){int p=(k-1)/2; if(hp[p].s<=v.s)break; hp[k]=hp[p]; k=p;} hp[k]=v; }
static Node pop(Node *hp, int *n){ Node top=hp[0]; Node v=hp[--(*n)]; int k=0; for(;;){int c=2*k+1; if(c>=*n)break; if(c+1<*n && hp[c+1].s<hp[c].s)c++; if(hp[c].s>=v.s)break; hp[k]=hp[c]; k=c;} hp[k]=v; return top; }
// h: bed elevation (in/out). K: erodibility multiplier. area/surf: outputs. inflow_idx/inflow_area: river entries.
void erode(double *h, const float *K, double *area, double *surf, int nx, int ny, int iters, double dtK, double m,
           double base, double dx, const int *inflow_idx, const double *inflow_area, int n_in, double kd, double eps, double acrit){
    int N=nx*ny; int *parent=malloc(N*sizeof(int)); int *order=malloc(N*sizeof(int)); char *seen=malloc(N);
    float *dist=malloc(N*sizeof(float)); double *snew=malloc(N*sizeof(double)); double *tmp=malloc(N*sizeof(double));
    Node *hp=malloc((N+8)*sizeof(Node)); int ox[8]={1,1,0,-1,-1,-1,0,1}, oy[8]={0,1,1,1,0,-1,-1,-1};
    for(int it=0; it<iters; it++){
        memset(seen,0,N); int hn=0, no=0;
        for(int y=0;y<ny;y++){ int i=y*nx; h[i]=base; surf[i]=base; parent[i]=-1; dist[i]=1; seen[i]=1; push(hp,&hn,(Node){base,i}); }
        while(hn>0){ Node c=pop(hp,&hn); int i=c.i; order[no++]=i; int cx=i%nx, cy=i/nx;
            for(int k=0;k<8;k++){ int x=cx+ox[k], y=cy+oy[k]; if(x<0||y<0||x>=nx||y>=ny)continue; int j=y*nx+x; if(seen[j])continue;
                double d=(k&1)?1.41421356*dx:dx; double s=h[j]; double smin=c.s+eps*d; if(s<smin)s=smin;
                seen[j]=1; surf[j]=s; parent[j]=i; dist[j]=(float)d; push(hp,&hn,(Node){s,j}); } }
        for(int i=0;i<N;i++) area[i]=dx*dx;
        for(int k=0;k<n_in;k++) area[inflow_idx[k]]+=inflow_area[k];
        for(int k=N-1;k>=0;k--){ int i=order[k]; if(parent[i]>=0) area[parent[i]]+=area[i]; }
        for(int k=0;k<N;k++){ int i=order[k]; if(parent[i]<0){ snew[i]=base; continue; }
            double ae=area[i]-acrit; if(ae<0)ae=0; double f=dtK*K[i]*pow(ae,m)/dist[i]; /* small catchments do not cut channels */ snew[i]=(surf[i]+f*snew[parent[i]])/(1.0+f); }
        for(int i=0;i<N;i++){ if(snew[i]<h[i]) h[i]=snew[i]; surf[i]=snew[i]>h[i]?snew[i]:h[i]; }
        if(kd>0){ memcpy(tmp,h,N*sizeof(double));
            for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x; h[i]=tmp[i]+kd*(tmp[i-1]+tmp[i+1]+tmp[i-nx]+tmp[i+nx]-4*tmp[i]); } }
    }
    free(parent);free(order);free(seen);free(dist);free(snew);free(tmp);free(hp);
}
