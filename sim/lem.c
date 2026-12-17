// Landscape evolution kernel: tectonic uplift against rivers, slopes, sediment and waves.
//
// One step, in order:
//   1. uplift           h += U dt
//   2. flood            priority-flood from the domain edge gives the sea, the lakes, a drainage tree
//                       and an order to work in. Each cell drains to its steepest lower neighbour.
//   3. discharge        rainfall is summed down the tree
//   4. river incision   implicit stream-power law on the water surface; the bed is cut where the new
//                       surface falls below it, so lakes last until their outlet is cut down
//   5. slope failure    no slope steeper than the rock can hold
//   6. sediment         eroded rock travels down the tree; it fills lakes and settles where rivers
//                       run gently, and what reaches the sea builds out from the river mouth
//   7. waves            exposed shores are cut back to a platform just below sea level
//   8. soil creep       a little diffusion on land
//
// Arrays are row-major, nx by ny. The domain edge must be sea.
#include <stdlib.h>
#include <math.h>
#include <string.h>

typedef struct { double s; int i; } Node;
static void push(Node *hp, int *n, Node v){ int k=(*n)++; while(k>0){int p=(k-1)/2; if(hp[p].s<=v.s)break; hp[k]=hp[p]; k=p;} hp[k]=v; }
static Node pop(Node *hp, int *n){ Node top=hp[0]; Node v=hp[--(*n)]; int k=0; for(;;){int c=2*k+1; if(c>=*n)break; if(c+1<*n && hp[c+1].s<hp[c].s)c++; if(hp[c].s>=v.s)break; hp[k]=hp[c]; k=c;} hp[k]=v; return top; }

// A fixed pseudo-random stretch of each link's length, 0.85 to 1.15. It stops valleys lining up with the grid.
static inline double jit(int i, int j){ unsigned a = i<j?i:j, b = i<j?j:i; unsigned x = a*2654435761u ^ (b+0x9e3779b9u)*2246822519u; x ^= x>>15; x *= 2246822519u; x ^= x>>13; return 0.85 + 0.30*(x & 0xffff)/65535.0; }

void lem(double *h, float *sed, float *wave, const float *U, const float *K, const float *P, const float *Sc, const float *expo,
         double *q_out, double *surf_out, unsigned char *ocean_out, int *recv_out,
         int nx, int ny, double dx, int iters, double dt, double sea,
         double m, double P0, double Ksed, double G, double Sdep, double kd, double kw, double Kref, double eps, double keep){
    int N=nx*ny;
    int *recv=malloc(N*sizeof(int)), *order=malloc(N*sizeof(int));
    char *state=malloc(N); unsigned char *ocean=malloc(N);
    float *dist=malloc(N*sizeof(float)), *ero=malloc(N*sizeof(float));
    double *surf=malloc(N*sizeof(double)), *snew=malloc(N*sizeof(double)), *q=malloc(N*sizeof(double)), *qs=malloc(N*sizeof(double)), *msrc=malloc(N*sizeof(double)), *tmp=malloc(N*sizeof(double));
    Node *hp=malloc((N+8)*sizeof(Node));
    int ox[8]={1,1,0,-1,-1,-1,0,1}, oy[8]={0,1,1,1,0,-1,-1,-1};
    double cell=dx*dx;
    for(int it=0; it<iters; it++){
        for(int i=0;i<N;i++) h[i]+=U[i]*dt;
        // ---- flood
        memset(state,0,N); int hn=0, no=0;
        for(int y=0;y<ny;y++) for(int x=0;x<nx;x++){ if(x>0&&y>0&&x<nx-1&&y<ny-1) continue; int i=y*nx+x;
            ocean[i]=h[i]<sea; surf[i]=ocean[i]?sea:h[i]; recv[i]=-1; dist[i]=(float)dx; state[i]=1; push(hp,&hn,(Node){surf[i],i}); }
        while(hn>0){ Node c=pop(hp,&hn); int i=c.i; int cx=i%nx, cy=i/nx; int isseed=(recv[i]==-1);
            state[i]=2; order[no++]=i;
            double best=-1; int br=-1; float bd=(float)dx;
            for(int k=0;k<8;k++){ int x=cx+ox[k], y=cy+oy[k]; if(x<0||y<0||x>=nx||y>=ny)continue; int j=y*nx+x; double d=(k&1)?1.41421356*dx:dx;
                if(state[j]==2){ if(!isseed){ double sl=(surf[i]-surf[j])/(d*jit(i,j)); if(sl>best){best=sl;br=j;bd=(float)d;} } continue; }
                if(state[j]==1) continue;
                double s=h[j];
                if(ocean[i] && s<sea){ s=sea; ocean[j]=1; } else { double smin=surf[i]+eps*d; if(s<smin)s=smin; ocean[j]=0; }
                surf[j]=s; recv[j]=-2; state[j]=1; push(hp,&hn,(Node){s,j}); }
            if(!isseed){ recv[i]=br; dist[i]=bd; } }
        // ---- discharge
        for(int i=0;i<N;i++) q[i]=P[i]*cell;
        for(int k=N-1;k>=0;k--){ int i=order[k]; if(recv[i]>=0) q[recv[i]]+=q[i]; }
        // ---- river incision
        for(int k=0;k<N;k++){ int i=order[k]; ero[i]=0;
            if(recv[i]<0 || ocean[i]){ snew[i]=surf[i]; continue; }
            double Ke=(sed[i]>0.3 && Ksed>K[i])?Ksed:K[i];
            double f=Ke*dt*pow(q[i]/P0,m)/dist[i];
            snew[i]=(surf[i]+f*snew[recv[i]])/(1.0+f);
            if(snew[i]<h[i]){ ero[i]=(float)(h[i]-snew[i]); h[i]=snew[i]; } }
        // ---- slope failure
        for(int k=0;k<N;k++){ int i=order[k]; int r=recv[i]; if(r<0||ocean[i])continue;
            double lim=(ocean[r]?sea:h[r])+Sc[i]*dist[i]; if(h[i]>lim){ ero[i]+=(float)(h[i]-lim); h[i]=lim; } }
        for(int i=0;i<N;i++){ if(ero[i]>0){ sed[i]-=ero[i]; if(sed[i]<0)sed[i]=0; } surf[i]=snew[i]>h[i]?snew[i]:h[i]; }
        // ---- sediment
        memset(qs,0,N*sizeof(double)); memset(msrc,0,N*sizeof(double));
        for(int k=N-1;k>=0;k--){ int i=order[k]; int r=recv[i]; if(ocean[i]||r<0)continue;
            double load=qs[i]+ero[i]*cell/dt, d=0;
            if(surf[i]>h[i]+1e-3){ d=surf[i]-h[i]; double mx=load*dt/cell; if(d>mx)d=mx; }
            else if(G>0){ double hr=ocean[r]?sea:h[r]; double sl=(h[i]-hr)/dist[i];
                if(sl<Sdep){ d=G*load/(q[i]/P0)*dt; double mx=load*dt/cell; if(d>mx)d=mx; double room=(Sdep-sl)*dist[i]; if(d>room)d=room; } }
            if(d>0){ h[i]+=d; sed[i]+=(float)d; load-=d*cell/dt; if(load<0)load=0; }
            if(ocean[r]) msrc[r]+=load; else qs[r]+=load; }
        // ---- the sea: river sediment builds out from each mouth, filling low water first and wandering as it goes
        for(int c=0;c<N;c++){ if(msrc[c]<=0)continue; double V=msrc[c]*dt*keep; int cur=c; double top=sea+0.3; unsigned rs=(unsigned)c*2654435761u+(unsigned)it*40503u;
            for(int step=0; step<600 && V>0; step++){
                double room=top-h[cur]; if(room>0){ double lay=room<6.0?room:6.0; double f=lay*cell; if(f>V)f=V; h[cur]+=f/cell; sed[cur]+=(float)(f/cell); V-=f; }
                if(V<=0)break;
                int cx=cur%nx, cy=cur/nx, bn=-1; double bw=0;
                for(int k=0;k<8;k++){ int x=cx+ox[k], y=cy+oy[k]; if(x<1||y<1||x>=nx-1||y>=ny-1)continue; int j=y*nx+x; if(h[j]>=top)continue;
                    rs=rs*1664525u+1013904223u; double wgt=(top-h[j])*(0.3+((rs>>8)&0xffff)/65535.0); if(wgt>bw){bw=wgt;bn=j;} }
                if(bn<0)break; cur=bn; } }
        // ---- waves: an exposed shore is undermined until it falls, leaving a platform just below the sea.
        // kw is how fast a fully exposed cliff of reference rock retreats, in metres a year.
        if(kw>0) for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x;
            double Ke=(sed[i]>0.3 && Ksed>K[i])?Ksed:K[i];
            if(ocean[i]){ if(h[i]>sea-10 && expo[i]>0.3){ h[i]-=0.1*kw*expo[i]*(Ke/Kref)*dt; if(h[i]<sea-10)h[i]=sea-10; } continue; }
            if(!(ocean[i-1]||ocean[i+1]||ocean[i-nx]||ocean[i+nx])) continue;
            wave[i]+=(float)(kw*expo[i]*(Ke/Kref)*dt/dx);
            if(wave[i]>=1){ wave[i]=0; if(h[i]>sea-2){ h[i]=sea-2; sed[i]=0; } } }
        // ---- soil creep
        if(kd>0){ memcpy(tmp,h,N*sizeof(double)); double c=kd*dt/cell;
            for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x; if(ocean[i])continue; double s=0;
                int nb[4]={i-1,i+1,i-nx,i+nx}; for(int k=0;k<4;k++){ double v=tmp[nb[k]]; if(ocean[nb[k]]&&v<sea)v=sea; s+=v; }
                h[i]=tmp[i]+c*(s-4*tmp[i]); } }
    }
    memcpy(q_out,q,N*sizeof(double)); memcpy(surf_out,surf,N*sizeof(double)); memcpy(ocean_out,ocean,N); memcpy(recv_out,recv,N*sizeof(int));
    free(recv);free(order);free(state);free(ocean);free(dist);free(ero);free(surf);free(snew);free(q);free(qs);free(msrc);free(tmp);free(hp);
}
