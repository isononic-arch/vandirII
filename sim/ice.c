// Ice-age kernel: the heavy loops behind sim/ice.py.
//
// The method is Hergarten (2021), "Modeling glacial and fluvial landform evolution at large scales using a
// stream-power approach" (ESurf 9:937): ice is routed down the ice surface like water, so each cell carries an ice
// flux, and glacial erosion is a stream-power law in that flux. The U shape comes from his "swath": every cell's
// flux is handed to all cells within half a glacier width of it, so a whole valley-wide strip erodes with the
// trunk's flux and its own slope, and the walls are pushed out by a flat floor.
// Two extensions follow Hergarten's own discussion and the papers he cites:
//   - a finite ice thickness, inverted from the flux with the shallow-ice flux law plus sliding (Cuffey and
//     Paterson 2010), so erosion can follow the ice-surface slope and the bed can sink below its outlet
//     (overdeepenings, rock basins, fjords);
//   - an effective-pressure factor (Hallet 1979: abrasion needs ice pressing on the bed) and a calving front at
//     flotation plus 50 m (Van der Veen 1996), so ice near flotation stops cutting and fjords shallow to sills;
//     and the glaciohydraulic supercooling limit (Alley et al. 1998; Cook and Swift 2012) on how steeply a bed may
//     climb out of an overdeepening.
//
// Functions (all arrays row-major, nx by ny):
//   ice_route    priority flood of a surface from the domain edge: drainage tree, downstream-first order
//   ice_balance  ice flux, glacier width and ice thickness down the tree; calving where ice would float
//   ice_spread   the swath: each cell's flux, ice surface and slope handed to every cell within half its width
//   ice_erode    explicit glacial erosion over many short substeps, till first, then bedrock
//   ice_debris   eroded rock carried down the ice and dropped where the ice melts or calves
//   ice_relax    slopes steeper than the rock can hold fail, lowest cells first (paraglacial rockfall)
#include <stdlib.h>
#include <math.h>
#include <string.h>

typedef struct { double s; int i; } Node;
static void push(Node *hp, int *n, Node v){ int k=(*n)++; while(k>0){int p=(k-1)/2; if(hp[p].s<v.s || (hp[p].s==v.s && hp[p].i<v.i))break; hp[k]=hp[p]; k=p;} hp[k]=v; }
static int less(Node a, Node b){ return a.s<b.s || (a.s==b.s && a.i<b.i); }
static Node pop(Node *hp, int *n){ Node top=hp[0]; Node v=hp[--(*n)]; int k=0; for(;;){int c=2*k+1; if(c>=*n)break; if(c+1<*n && less(hp[c+1],hp[c]))c++; if(!less(hp[c],v))break; hp[k]=hp[c]; k=c;} hp[k]=v; return top; }

// The same fixed stretch of each link's length as sim/lem.c, so flow paths do not line up with the grid.
static inline double jit(int i, int j){ unsigned a = i<j?i:j, b = i<j?j:i; unsigned x = a*2654435761u ^ (b+0x9e3779b9u)*2246822519u; x ^= x>>15; x *= 2246822519u; x ^= x>>13; return 0.85 + 0.30*(x & 0xffff)/65535.0; }

static const int OX[8]={1,1,0,-1,-1,-1,0,1}, OY[8]={0,1,1,1,0,-1,-1,-1};

void ice_route(const double *s, double *sf, int *recv, int *order, float *dist, int nx, int ny, double dx, double eps){
    int N=nx*ny;
    char *state=calloc(N,1); Node *hp=malloc((N+8)*sizeof(Node)); int hn=0, no=0;
    for(int y=0;y<ny;y++) for(int x=0;x<nx;x++){ if(x>0&&y>0&&x<nx-1&&y<ny-1) continue; int i=y*nx+x;
        sf[i]=s[i]; recv[i]=-1; dist[i]=(float)dx; state[i]=1; push(hp,&hn,(Node){sf[i],i}); }
    while(hn>0){ Node c=pop(hp,&hn); int i=c.i, cx=i%nx, cy=i/nx; int seed=(recv[i]==-1);
        state[i]=2; order[no++]=i;
        double best=-1; int br=-1; float bd=(float)dx;
        for(int k=0;k<8;k++){ int x=cx+OX[k], y=cy+OY[k]; if(x<0||y<0||x>=nx||y>=ny)continue; int j=y*nx+x; double d=(k&1)?1.41421356*dx:dx;
            if(state[j]==2){ if(!seed){ double sl=(sf[i]-sf[j])/(d*jit(i,j)); if(sl>best){best=sl;br=j;bd=(float)d;} } continue; }
            if(state[j]==1) continue;
            double v=s[j], lo=sf[i]+eps*d; if(v<lo)v=lo;
            sf[j]=v; recv[j]=-2; state[j]=1; push(hp,&hn,(Node){v,j}); }
        if(!seed){ recv[i]=br; dist[i]=bd; } }
    free(state); free(hp);
}

// Ice flux per unit width q = u H with u = (rho g S H)^3 (Ad H + As): internal deformation plus Weertman sliding.
static double thickness(double q, double S, double rg, double Ad, double As){
    if(q<=0) return 0;
    double c=pow(rg*S,3.0);
    double H=pow(q/(c*As),0.25);                       // sliding alone, then Newton on the full law
    for(int it=0; it<30; it++){ double f=c*(Ad*H+As)*H*H*H*H-q, df=c*(5*Ad*H+4*As)*H*H*H; double Hn=H-f/df; if(Hn<=0.5*H)Hn=0.5*H; if(fabs(Hn-H)<1e-3*H){H=Hn;break;} H=Hn; }
    return H;
}

// Balance flux and thickness (Budd and Warner 1996; Le Brocq et al. 2006): ice made at each cell is passed down the
// ice surface to all lower neighbours in proportion to slope^p times contour length (Quinn et al. 1991). Flux per
// unit width is then the cell's flux over its width, which is right both for sheets and for valley tongues.
// Where the ice reaches water too deep to stay grounded (flotation plus H0, Van der Veen 1996) it calves.
// Hs is the current ice thickness: it sets a floor under the flux-derived thickness (the plastic dome) and steers
// flow towards thicker ice, which moves faster (flux ~ H^5; the steering that cuts fjords, Kessler et al. 2008).
void ice_mfd(const int *order, const int *recv, const double *sf, const double *M, const double *S, const double *depth, const double *Hs,
             double *Q, double *H, unsigned char *calve, int nx, int ny, double dx,
             double p, double rg, double Ad, double As, double fratio, double H0, double steer){
    int N=nx*ny; double cell=dx*dx; double *qin=calloc(N,sizeof(double));
    for(int k=N-1;k>=0;k--){ int i=order[k]; double qi=qin[i]+M[i]*cell; calve[i]=0;
        if(qi<=0){ Q[i]=0; H[i]=0; continue; }
        double h=thickness(qi/dx, S[i], rg, Ad, As);
        Q[i]=qi; H[i]=h; double hf=h>Hs[i]?h:Hs[i];
        if(depth[i]>0 && hf<fratio*depth[i]+H0){ calve[i]=1; H[i]=0; continue; }
        int cx=i%nx, cy=i/nx; double w[8], ws=0;
        for(int q=0;q<8;q++){ w[q]=0; int x=cx+OX[q], y=cy+OY[q]; if(x<0||y<0||x>=nx||y>=ny)continue; int j=y*nx+x;
            double d=(q&1)?1.41421356*dx:dx; double sl=(sf[i]-sf[j])/d; if(sl<=0)continue;
            w[q]=pow(sl,p)*((q&1)?0.354:0.5)*pow(1.0+Hs[j],steer); ws+=w[q]; }
        if(ws<=0){ if(recv[i]>=0) qin[recv[i]]+=qi; continue; }
        for(int q=0;q<8;q++){ if(w[q]<=0)continue; int j=(cy+OY[q])*nx+cx+OX[q]; qin[j]+=qi*w[q]/ws; } }
    free(qin);
}

// Single-path ice flux down the drainage tree (Hergarten 2021) and glacier width ~ flux^wexp. Stops at calving cells.
void ice_balance(const int *order, const int *recv, const double *M, const unsigned char *calve, double *Q, double *W,
                 int N, double dx, double wref, double qref, double wexp){
    double cell=dx*dx; double *qin=calloc(N,sizeof(double));
    for(int k=N-1;k>=0;k--){ int i=order[k]; double qi=qin[i]+M[i]*cell;
        if(qi<=0){ Q[i]=0; W[i]=0; continue; }
        double w=wref*pow(qi/qref,wexp); if(w<0.5*dx)w=0.5*dx;
        Q[i]=qi; W[i]=w;
        if(calve[i]) continue;
        if(recv[i]>=0) qin[recv[i]]+=qi; }
    free(qin);
}

// The swath (Hergarten 2021): every glacier cell hands its erosive power to the ground within half its width that
// lies under its ice surface. Power = (q / qref)^m, with q the glacier's flux per unit width, tapered across the
// glacier as sliding is in a channel, 1 - (r/R)^4 (Nye 1965). Each cell keeps the strongest claim; the slope that
// multiplies it is the cell's own (Hergarten 2021).
void ice_spread(const double *Q, const double *qe, const double *W, const double *s, const double *S, const double *z, const unsigned char *calve,
                double *P, double *sext, double *Sext, int *src, int nx, int ny, double dx, double qref, double m){
    int N=nx*ny;
    for(int i=0;i<N;i++){ P[i]=0; sext[i]=-1e30; Sext[i]=0; src[i]=-1; }
    for(int i=0;i<N;i++){ if(Q[i]<=0 || calve[i] || qe[i]<=0) continue;
        int cx=i%nx, cy=i/nx; double r=0.5*W[i]/dx; if(r<0.5)r=0.5; int R=(int)ceil(r); double r2=r*r;
        double p0=pow(qe[i]/qref,m);
        for(int oy=-R;oy<=R;oy++){ int y=cy+oy; if(y<0||y>=ny)continue;
            for(int ox=-R;ox<=R;ox++){ int x=cx+ox; if(x<0||x>=nx)continue; double d2=ox*ox+oy*oy; if(d2>r2 && (ox||oy))continue;
                int j=y*nx+x; if(j!=i && z[j]>=s[i]) continue;            // only ground under this glacier's surface
                double t=d2/r2; double p=p0*(1.0-t*t); if(j==i)p=p0;
                if(p>P[j] || (p==P[j] && src[j]>i)){ P[j]=p; sext[j]=s[i]; Sext[j]=S[i]; src[j]=i; } } } }
}

// Erosion over `dt` in CFL-limited substeps. Sext here is each cell's own ice-surface slope S. Floor: K erod N P S, where N is the share of the ice's weight not
// carried by water (Hallet 1979), stopped where the climb out of a basin is too steep (supercooling). Walls: an
// extra K erod N P S a S_bed toward the lowest neighbour, never below it, so walls retreat behind a widening floor.
void ice_erode(double *b, double *T, double *V, const double *P, const double *sext, const double *Sext, const double *zf, const double *Ld,
               const double *erod, const unsigned char *marine, int nx, int ny, double dx, double dt,
               double K, double wall, double sea, double fratio, double csc, double till_erod, double cfl, double rmax, double sbasin, int *nsub_out){
    int N=nx*ny; double cell=dx*dx;
    int *act=malloc(N*sizeof(int)); int na=0; double *dz=malloc(N*sizeof(double));
    double kmax=0;
    for(int i=0;i<N;i++){ if(P[i]<=0) continue; act[na++]=i;
        double e=erod[i]>till_erod?erod[i]:till_erod; double c=K*P[i]*Sext[i]*e*(wall>1?wall:1); if(c>kmax)kmax=c; }
    // every substep is capped at rmax h, and walls never pass their lowest neighbour, so steps of at most `cfl`
    // metres of change are stable without the advective CFL limit (cfl is read here in metres)
    int ns=1; if(kmax>0){ ns=(int)ceil(dt*rmax/cfl); if(ns<1)ns=1; }
    double h=dt/ns;
    for(int st=0; st<ns; st++){
        for(int a=0;a<na;a++){ int j=act[a]; dz[j]=0; double z=b[j]+T[j]; double Hj=sext[j]-z; if(Hj<=0) continue;
            double Nf=1.0; if(marine[j] && z<sea){ Nf=1.0-fratio*(sea-z)/Hj; if(Nf<=0) continue; }
            int cx=j%nx, cy=j/nx; double sb=0, zl=z;
            for(int k=0;k<8;k++){ int x=cx+OX[k], y=cy+OY[k]; if(x<0||y<0||x>=nx||y>=ny)continue; int n=y*nx+x; double d=(k&1)?1.41421356*dx:dx;
                double zn=b[n]+T[n]; double sl=(z-zn)/d; if(sl>sb){sb=sl; zl=zn;} }
            double e=T[j]>0?till_erod:erod[j];
            double c=K*P[j]*Sext[j]*e*Nf*h;
            double sbs=Sext[j]<sbasin?Sext[j]:sbasin;
            double df=(zf[j]-z>csc*sbs*Ld[j])?0:c;                       // supercooling: no deeper
            double dw=c*wall*sb; if(dw>z-zl) dw=z-zl;            // walls stop at the floor
            dz[j]=df+dw; if(dz[j]>rmax*h) dz[j]=rmax*h; }                // no faster than the fastest glaciers
        for(int a=0;a<na;a++){ int j=act[a]; double d=dz[j]; if(d<=0) continue;
            if(T[j]>0){ double t=d<T[j]?d:T[j]; T[j]-=t; } else b[j]-=d;          // till goes first, then rock
            V[j]+=d*cell; } }
    *nsub_out=ns;
    free(act); free(dz);
}

// A perfectly plastic ice surface (Nye 1952), built inward from the ice margin as palaeo ice-sheet reconstructions
// do (Gowan et al. 2016): the surface climbs at tau / (rho g H) per metre, so it is steep at the margin and nearly
// flat over thick ice. Dijkstra order on surface height; bed that pokes through stays bare (a nunatak).
void ice_plastic(const double *b, const unsigned char *in, double *s, int nx, int ny, double dx, double k, double hmin){
    int N=nx*ny; char *done=calloc(N,1); Node *hp=malloc((8*N+8)*sizeof(Node)); int hn=0;
    for(int i=0;i<N;i++){ s[i]=b[i]; if(!in[i]) { done[i]=1; continue; }
        int cx=i%nx, cy=i/nx, edge=(cx==0||cy==0||cx==nx-1||cy==ny-1);
        for(int q=0;q<8 && !edge;q++){ int x=cx+OX[q], y=cy+OY[q]; if(!in[y*nx+x]) edge=1; }
        if(edge) push(hp,&hn,(Node){b[i],i}); else s[i]=1e30; }
    while(hn>0){ Node c=pop(hp,&hn); int i=c.i; if(done[i]) continue; done[i]=1; s[i]=c.s;
        double H=s[i]-b[i]; if(H<hmin)H=hmin; int cx=i%nx, cy=i/nx;
        for(int q=0;q<8;q++){ int x=cx+OX[q], y=cy+OY[q]; if(x<0||y<0||x>=nx||y>=ny)continue; int j=y*nx+x; if(done[j])continue;
            double d=(q&1)?1.41421356*dx:dx; double v=s[i]+d*k/H; if(v<b[j])v=b[j];
            if(v<s[j]){ s[j]=v; push(hp,&hn,(Node){v,j}); } } }
    free(done); free(hp);
}

// Ice-surface slope along the flow path, averaged over at least `L` metres downstream (longitudinal stresses
// couple the ice over a few thicknesses; Kamb and Echelmeyer 1986). Clamped to [smin, smax].
// Only ice-covered cells count, so the drop off an ice front into open water is not read as a surface slope.
void ice_pathslope(const int *recv, const float *dist, const double *sf, const double *H, double *S, int N, double L, double smin, double smax){
    for(int i=0;i<N;i++){ int j=i; double d=0; while(d<L){ int r=recv[j]; if(r<0 || (H[r]<=0 && H[i]>0))break; d+=dist[j]; j=r; }
        double s=d>0?(sf[i]-sf[j])/d:smin; if(s<smin)s=smin; if(s>smax)s=smax; S[i]=s; }
}

// Distance from each cell to the lip of the closed basin it lies in (0 outside basins), along the bed's own
// drainage tree. zf is the bed filled to its spill points, order is downstream-first.
void ice_lip(const int *order, const int *recv, const float *dist, const double *z, const double *zf, double *Ld, int N){
    for(int k=0;k<N;k++){ int i=order[k]; int r=recv[i];
        if(r<0 || zf[i]-z[i]<1e-6) Ld[i]=0; else Ld[i]=Ld[r]+dist[i]; }
}

// Debris travels with the ice and is dropped in proportion to the ice that melts or calves at each cell.
void ice_debris(const int *order, const int *recv, const double *Q, const double *M, const unsigned char *calve, const double *V,
                double *dep, int N, double dx){
    double cell=dx*dx; double *qin=calloc(N,sizeof(double)), *din=calloc(N,sizeof(double));
    for(int k=N-1;k>=0;k--){ int i=order[k]; double D=din[i]+V[i]; if(D<=0 && Q[i]<=0) continue;
        double in=qin[i]+(M[i]>0?M[i]*cell:0), out=calve[i]?0:Q[i];
        double keep=(in>0)?out/in:0; if(keep>1)keep=1; if(keep<0)keep=0;
        int r=recv[i]; if(r<0) keep=0;
        dep[i]+=D*(1-keep);
        if(keep>0){ din[r]+=D*keep; qin[r]+=out; } }
    free(qin); free(din);
}

// No slope steeper than Sc: cells are visited from lowest to highest and capped by their lower neighbours.
void ice_relax(double *z, const double *Sc, const int *asc, const unsigned char *active, int nx, int ny, double dx){
    int N=nx*ny;
    for(int k=0;k<N;k++){ int i=asc[k]; if(!active[i]) continue; int cx=i%nx, cy=i/nx; double lim=z[i];
        for(int q=0;q<8;q++){ int x=cx+OX[q], y=cy+OY[q]; if(x<0||y<0||x>=nx||y>=ny)continue; int j=y*nx+x; if(z[j]>=z[i])continue;
            double d=(q&1)?1.41421356*dx:dx; double c=z[j]+Sc[i]*d; if(c<lim)lim=c; }
        z[i]=lim; }
}
