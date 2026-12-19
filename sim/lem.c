// Landscape evolution kernel: tectonic uplift against rivers, slopes, sediment and waves.
//
// One step, in order:
//   1. uplift           h += U dt
//   2. flood            priority-flood from the domain edge gives the sea, the lakes and an order to work in
//   3. routing          each cell drains to one lower neighbour, drawn at random each step so that on average the
//                       water follows the true slope, not the eight grid directions (unbiased stochastic D8)
//   4. discharge        rainfall is summed down the tree
//   5. river incision   implicit stream-power law on the water surface; loose sediment is stripped first, then
//                       the rock beneath at the rock's rate; lakes last until their outlet is cut down
//   6. lateral erosion  bigger rivers undercut the bank on the outside of each bend, so valleys grow flat floors
//                       (Langston and Tucker 2018)
//   7. slope failure    no slope steeper than the rock can hold, measured on the true (facet) gradient
//   8. sediment         eroded rock travels down the tree; it fills lakes, and where rivers run gently it settles
//                       across the valley floor; a share of what reaches the sea builds out from the river mouth (more
//                       on quiet, tideless coasts), never closing a strait, and the rest is carried off to deep water
//   9. the shore        waves sort loose sediment towards an equilibrium shoreface and a beach berm (Dean profile),
//                       spreading it along the coast; sheltered shores keep their deltas and flats
//  10. waves            exposed shores are cut back; a beach at the cliff foot shields it (Limber and Murray 2011),
//                       and part of the fallen cliff becomes beach sand
//  11. soil creep       a little diffusion on land
//
// Arrays are row-major, nx by ny. The domain edge must be sea.
#include <stdlib.h>
#include <math.h>
#include <string.h>

typedef struct { double s; int i; } Node;
static void push(Node *hp, int *n, Node v){ int k=(*n)++; while(k>0){int p=(k-1)/2; if(hp[p].s<=v.s)break; hp[k]=hp[p]; k=p;} hp[k]=v; }
static Node pop(Node *hp, int *n){ Node top=hp[0]; Node v=hp[--(*n)]; int k=0; for(;;){int c=2*k+1; if(c>=*n)break; if(c+1<*n && hp[c+1].s<hp[c].s)c++; if(hp[c].s>=v.s)break; hp[k]=hp[c]; k=c;} hp[k]=v; return top; }

// A repeatable random number in [0,1) for a cell and a salt.
static inline double rnd(unsigned i, unsigned salt){ unsigned x = i*2654435761u ^ (salt+0x9e3779b9u)*2246822519u; x ^= x>>15; x *= 2246822519u; x ^= x>>13; x *= 3266489917u; x ^= x>>16; return (x & 0xffffff)/16777216.0; }

static const int ox[8]={1,1,0,-1,-1,-1,0,1}, oy[8]={0,1,1,1,0,-1,-1,-1};      // E, SE, S, SW, W, NW, N, NE

// Would raising cell i to dry land cut the water round it in two? The eight neighbours are walked in order round
// the cell; wet ones that touch (8-connected) are one body of water. Two or more bodies means the cell is a strait.
static int splits_water(const double *h, int i, int nx, double sea){
    int w[8], comp=0, first=-1;
    for(int k=0;k<8;k++) w[k]=h[i+oy[k]*nx+ox[k]]<sea;
    for(int k=0;k<8;k++){ if(!w[k])continue;
        int prev=(k+7)&7, prev2=(k+6)&7;                            // joined to the wet neighbour before it in the ring, or,
        int joined=w[prev] || (!(k&1) && w[prev2]);                 // for a side cell, to the side cell beyond a dry corner
        if(!joined) comp++; if(first<0) first=k; }
    if(comp==0) return 0;                                           // the whole ring is water
    return comp>1;
}

// The steepest facet of the eight triangles round a cell (Tarboton 1997). Returns its slope; *card and *diag are the
// facet's two corner directions and *pdiag the share of the flow direction that leans to the diagonal one, chosen so
// that a step to the diagonal with that probability moves, on average, straight down the facet.
static double facet(const double *z, int i, int nx, double dx, int *card, int *diag, double *pdiag){
    double z0=z[i], best=0; *card=-1;
    for(int c=0;c<8;c+=2) for(int e=-1;e<=1;e+=2){ int d=(c+e+8)&7;
        double zc=z[i+oy[c]*nx+ox[c]], zd=z[i+oy[d]*nx+ox[d]], s1=(z0-zc)/dx, s2=(zc-zd)/dx, s, p;
        if(s2<=0){ s=s1; p=0; }                                     // the facet's gradient points at the cardinal
        else if(s1<s2){ s=(z0-zd)/(1.41421356*dx); p=1; }          // ... or past the diagonal
        else { s=sqrt(s1*s1+s2*s2); p=s2/s1; }                      // ... or between them
        if(s>best){ best=s; *card=c; *diag=d; *pdiag=p; } }
    return best;
}

// The highest a cell can stand before its steepest facet passes the slope Sc. z holds the neighbours.
static double facet_limit(const double *z, int i, int nx, double dx, double Sc){
    double lim=INFINITY;
    for(int c=0;c<8;c+=2) for(int e=-1;e<=1;e+=2){ int d=(c+e+8)&7;
        double zc=z[i+oy[c]*nx+ox[c]], zd=z[i+oy[d]*nx+ox[d]], s2=(zc-zd)/dx, l;
        if(s2<=0) l=zc+Sc*dx;
        else if(Sc>=1.41421356*s2) l=zc+dx*sqrt(Sc*Sc-s2*s2);
        else l=zd+1.41421356*dx*Sc;
        if(l<lim) lim=l; }
    return lim;
}

// Chamfer distance (m) from every cell to the nearest cell of the other kind (land/sea), up to cap.
static void shore_distance(const unsigned char *wet, float *D, int nx, int ny, double dx, double cap){
    int N=nx*ny; float dd=(float)(1.41421356*dx), d1=(float)dx;
    for(int i=0;i<N;i++) D[i]=(float)cap;
    for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x;
        if(wet[i]!=wet[i-1]||wet[i]!=wet[i+1]||wet[i]!=wet[i-nx]||wet[i]!=wet[i+nx]) D[i]=0.5f*d1; }
    for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x; float v=D[i];
        if(wet[i-1]==wet[i] && D[i-1]+d1<v)v=D[i-1]+d1; if(wet[i-nx]==wet[i] && D[i-nx]+d1<v)v=D[i-nx]+d1;
        if(wet[i-nx-1]==wet[i] && D[i-nx-1]+dd<v)v=D[i-nx-1]+dd; if(wet[i-nx+1]==wet[i] && D[i-nx+1]+dd<v)v=D[i-nx+1]+dd; D[i]=v; }
    for(int y=ny-2;y>0;y--) for(int x=nx-2;x>0;x--){ int i=y*nx+x; float v=D[i];
        if(wet[i+1]==wet[i] && D[i+1]+d1<v)v=D[i+1]+d1; if(wet[i+nx]==wet[i] && D[i+nx]+d1<v)v=D[i+nx]+d1;
        if(wet[i+nx+1]==wet[i] && D[i+nx+1]+dd<v)v=D[i+nx+1]+dd; if(wet[i+nx-1]==wet[i] && D[i+nx-1]+dd<v)v=D[i+nx-1]+dd; D[i]=v; }
}

void lem(double *h, float *sed, float *wave, const float *U, const float *K, const float *P, const float *Sc, const float *expo, const float *kept,
         double *q_out, double *surf_out, unsigned char *ocean_out, int *recv_out,
         int nx, int ny, double dx, int iters, double dt, double sea,
         double m, double P0, double Ksed, double G, double Sdep, double kd, double kw, double Kref, double eps, double keep,
         double sratio, double klat, double alat, double kcoast, double berm, double dean, double closure, double csand, double b0, double seed,
         double bq0, double bpow, double bmax, double bload, double bcut, double bg0, double bg1,
         double ach, double nlc,
         int gx0, int gy0, double pos_salt, int wsub, long long salt_fix, unsigned *salt_used, int grain){
    // ach (m2, 0 = off): channel heads. Rivers cut only where the runoff-weighted drainage area reaches about ach; below it
    //   the ground is hillslope, shaped by creep and slope failure alone (Montgomery and Dietrich 1988). The cut is scaled by
    //   1 / (1 + (ach/A)^2), so it fades in over a factor of about three in area rather than switching on at one cell.
    // nlc (0 = off): nonlinear soil creep (Roering, Kirchner and Dietrich 1999). Flux = kd S / (1 - (S/Sc)^2) with
    //   Sc = nlc x the cell's failure slope: convex hilltops, and straight slopes that steepen towards the failure angle.
    //   Run in as many sub-steps as stability needs. With nlc = 0 the creep is the linear diffusion it always was.
    // grain (0 = off, the original kernel exactly): bit flags of the grid-grain study (PROPOSAL, studies/grain/README.md),
    //   1  isotropic nonlinear creep: the creep factor 1 / (1 - (S/Sc)^2) reads the full slope at each cell edge (the
    //      edge-normal step plus the cross-slope from the cells either side), not the edge-normal step alone, which
    //      creeps slopes that face a grid axis faster than slopes that face a diagonal (the cone test's axis bias)
    //   2  nine-point creep: fluxes to the four diagonal neighbours too, weighted 2/3 (sides) and 1/3 (diagonals),
    //      the isotropic nine-point Laplacian, for linear and nonlinear creep alike
    // gx0, gy0: this raster's first column and row on the whole map's grid at this cell size. With gx0 >= 0 every random
    // draw is keyed on the cell's place on the whole map and on pos_salt (a step count from the caller), not on its index
    // in this raster or on the state of the land, so two overlapping crops draw the same numbers in their overlap
    // (sim/region.py). gx0 < 0 keeps the original draws exactly.
    #define RI(i) (gx0<0 ? (unsigned)(i) : ((unsigned)(gy0+(i)/nx)<<16) ^ (unsigned)(gx0+(i)%nx) ^ ((unsigned)(gy0+(i)/nx)>>16)*2654435761u)
    // Loose sediment erodes sratio times faster than the rock beneath it, but never faster than Ksed. Tying it to the
    // rock keeps alluvial reaches from flattening far below their bedrock neighbours (which made rivers too concave).
    #define KS(k) ((k)*sratio<Ksed?((k)*sratio>(k)?(k)*sratio:(k)):((Ksed>(k))?Ksed:(k)))
    int N=nx*ny;
    int *recv=malloc(N*sizeof(int)), *order=malloc(N*sizeof(int)), *parent=malloc(N*sizeof(int)), *don=malloc(N*sizeof(int)), *act=malloc(N*sizeof(int));
    char *state=malloc(N); unsigned char *ocean=malloc(N), *wet=malloc(N), *lake=malloc(N);
    float *dist=malloc(N*sizeof(float)), *ero=malloc(N*sizeof(float)), *D=malloc(N*sizeof(float)), *zeq=malloc(N*sizeof(float)), *qm=malloc(N*sizeof(float));
    double *surf=malloc(N*sizeof(double)), *snew=malloc(N*sizeof(double)), *q=malloc(N*sizeof(double)), *qs=malloc(N*sizeof(double)), *msrc=malloc(N*sizeof(double)), *tmp=malloc(N*sizeof(double)), *qn=malloc(N*sizeof(double));
    Node *hp=malloc((N+8)*sizeof(Node));
    // Floodplains and lake fills spread to a WIDTH IN METRES: 64 x (1 + sqrt(A km2)/3) m either side, at most 704 m, the
    // widths the 64 m run has always used (1 + sqrt(A)/3 cells of 64 m, at most 11). Counted in cells they were 8 times
    // narrower on 8 m cells. On 64 m cells AND COARSER the cell counts are exactly as before: the whole-map build runs
    // 256 m and 128 m stages first, and scaling their widths by 64/dx changed the finished 64 m map (found 19 December:
    // land 8,037 -> 8,051 km2, East's summit 1,812 -> 1,832 m). Only grids finer than 64 m use the width in metres.
    #define FPW(A) (dx>=64.0 ? 1+(int)(sqrt((A)/1e6)/3) : (int)floor(64.0*(1+(int)(sqrt((A)/1e6)/3))/dx+0.5))
    int wmax=dx>=64.0 ? 11 : (int)floor(704.0/dx+0.5); if(wmax<1)wmax=1; int *list=malloc((2*wmax+2)*sizeof(int));
    unsigned char *fell=malloc(N);
    // The delta walker's reach is an AREA: 600 cells of 64 m at 64 m, so 600 x (64/dx)^2 cells on finer grids.
    int walk=(int)(600.0*(64.0/dx)*(64.0/dx)+0.5); if(walk<600)walk=600;
    double cell=dx*dx;
    // The random draws change with the seed, the step and the state of the land, so repeated calls never repeat them.
    double sum=0; for(int i=0;i<N;i+=97) sum+=h[i];
    unsigned salt0 = (unsigned)(seed*7919.0) ^ (unsigned)(fmod(fabs(sum)*1e3, 4294967291.0));
    if(gx0>=0) salt0 = (unsigned)(seed*7919.0) ^ ((unsigned)pos_salt*2246822519u);
    // >>> salt replay (sim/planet.py, VANDIR_SALT_RECORD and VANDIR_SALT_REPLAY; off by default). The salt above depends on
    //     the whole raster's height, so any change anywhere re-draws every river's random choices. salt_fix >= 0 replaces it
    //     (a salt recorded from the agreed run); salt_used, when not NULL, receives the salt this call used. With
    //     salt_fix < 0 and salt_used NULL this is the original kernel exactly.
    if(salt_fix>=0) salt0 = (unsigned)salt_fix;
    if(salt_used) *salt_used = salt0;
    // <<< salt replay
    for(int it=0; it<iters; it++){
        unsigned salt = salt0 + 104729u*(unsigned)it;
        for(int i=0;i<N;i++) h[i]+=U[i]*dt;
        // ---- flood: the water surface everywhere, and an order from the sea upwards
        memset(state,0,N); int hn=0, no=0;
        for(int y=0;y<ny;y++) for(int x=0;x<nx;x++){ if(x>0&&y>0&&x<nx-1&&y<ny-1) continue; int i=y*nx+x;
            ocean[i]=h[i]<sea; surf[i]=ocean[i]?sea:h[i]; parent[i]=-1; state[i]=1; push(hp,&hn,(Node){surf[i],i}); }
        while(hn>0){ Node c=pop(hp,&hn); int i=c.i; int cx=i%nx, cy=i/nx;
            state[i]=2; order[no++]=i;
            for(int k=0;k<8;k++){ int x=cx+ox[k], y=cy+oy[k]; if(x<0||y<0||x>=nx||y>=ny)continue; int j=y*nx+x; if(state[j])continue;
                double d=(k&1)?1.41421356*dx:dx, s=h[j];
                if(ocean[i] && s<sea){ s=sea; ocean[j]=1; } else { double smin=surf[i]+eps*d; if(s<smin)s=smin; ocean[j]=0; }
                surf[j]=s; parent[j]=i; state[j]=1; push(hp,&hn,(Node){s,j}); } }
        // ---- routing. A cell drains into its steepest facet, to the cardinal or the diagonal corner at random, in the
        // proportion that keeps the mean direction true. The receiver is always lower, so it comes earlier in the order.
        for(int k=0;k<N;k++){ int i=order[k], p=parent[i];
            if(p<0){ recv[i]=-1; dist[i]=(float)dx; continue; }
            int r=p;
            if(!ocean[i]){ int c,d; double pd;
                if(facet(surf,i,nx,dx,&c,&d,&pd)>0){
                    int jc=i+oy[c]*nx+ox[c], jd=i+oy[d]*nx+ox[d], a=(rnd(RI(i),salt)<pd)?jd:jc, b=(a==jd)?jc:jd;
                    r = surf[a]<surf[i]?a : surf[b]<surf[i]?b : p; } }
            recv[i]=r; }
        // A link's length is the straight distance a few links down the river, shared out per link. A staircase of
        // cardinal and diagonal steps is then as long as the line it follows, so no direction gains a steeper slope.
        for(int k=0;k<N;k++){ int i=order[k], r=recv[i], n=0, e=i; if(r<0){ dist[i]=(float)dx; continue; }
            while(n<4 && recv[e]>=0){ e=recv[e]; n++; }
            double ddx=e%nx-i%nx, ddy=e/nx-i/nx; dist[i]=(float)(dx*sqrt(ddx*ddx+ddy*ddy)/n); }
        // ---- discharge, and each cell's main tributary
        for(int i=0;i<N;i++){ q[i]=P[i]*cell; don[i]=-1; tmp[i]=0; }
        for(int k=N-1;k>=0;k--){ int i=order[k], r=recv[i]; if(r<0)continue; q[r]+=q[i]; if(q[i]>tmp[r]){ tmp[r]=q[i]; don[r]=i; } }
        // ---- life-size rivers. The lands are squeezed, so their catchments are far smaller than those of the real rivers
        // they stand for. Above a flow of bq0 (a creek) the flow is multiplied by (flow/bq0)^bpow, at most bmax, so a
        // trunk river carries, cuts and deposits like one of real width while a headwater creek stays a creek.
        // The sand it carries still comes from its true, small catchment, so what it drops is worked out from the true flow
        // (qn): otherwise every trunk river would be starved of sand, cut its lowland below the sea and build no delta.
        // What it hands to the sea at its mouth, though, is the load of the big river it stands for (boost^bload): that
        // sand fills the valley the river cut when the sea stood low, as the Rhone, the Po and the Rhine have filled theirs.
        // With bg1 > 0 the boost is an exception, not the rule: it applies only inside the basins of the few biggest rivers,
        // judged by the natural flow at the river's mouth. Below bg0 a basin has none of it, above bg1 all of it, with a
        // smooth ramp between, so a basin near the line does not flick on and off as its divides shift.
        for(int i=0;i<N;i++) qn[i]=q[i];
        if(bpow>0 && bg1>0){
            for(int k=0;k<N;k++){ int i=order[k], r=recv[i]; qm[i] = (r<0||ocean[i]) ? 0.0f : ocean[r] ? (float)qn[i] : qm[r]; }
            for(int i=0;i<N;i++){ if(ocean[i])continue; double r=q[i]/bq0; if(r<=1)continue;
                double t=(qm[i]-bg0)/(bg1-bg0); if(t<=0)continue; if(t>1)t=1; t=t*t*(3-2*t);
                double b=pow(r,bpow*t); q[i]*=(b<bmax?b:bmax); } }
        else if(bpow>0) for(int i=0;i<N;i++){ if(ocean[i])continue; double r=q[i]/bq0; if(r>1){ double b=pow(r,bpow); q[i]*=(b<bmax?b:bmax); } }
        // ---- river incision. Loose sediment goes at KS(K); once it is gone the rock beneath goes at K.
        for(int k=0;k<N;k++){ int i=order[k]; ero[i]=0;
            if(recv[i]<0 || ocean[i]){ snew[i]=surf[i]; continue; }
            double qc=(bcut<1.0&&q[i]>qn[i])?qn[i]*pow(q[i]/qn[i],bcut):q[i];      // a big river runs on its own sand: only part of the boost cuts
            double a=dt*pow(qc/P0,m)/dist[i], sr=snew[recv[i]];
            if(ach>0){ double A=qn[i]/P0, r=ach/(A>1.0?A:1.0); a/=1.0+r*r; }
            double fr=K[i]*a, fs=KS(K[i])*a;
            double s=(surf[i]+fs*sr)/(1.0+fs), rock=h[i]-sed[i];
            if(s<rock){ s=(rock+fr*sr)/(1.0+fr); if(s>rock)s=rock; }
            snew[i]=s;
            if(s<h[i]){ double e=h[i]-s; ero[i]=(float)e; sed[i]=sed[i]>e?(float)(sed[i]-e):0; h[i]=s; } }
        // A lake is where the water stands above the ground once the rivers have cut. Ground lowered after this by bank
        // erosion or slope failure is not a lake: its debris must travel on down the river, not settle back where it fell.
        for(int i=0;i<N;i++) lake[i]=snew[i]>h[i]+1e-3;
        // ---- lateral erosion. Above a drainage area of alat km2 a river wears at the bank on the outside of each bend
        // (on a straight reach, at one side at random). Retreat = klat x (vertical stream power) x sqrt(area)/bend radius
        // (Langston and Tucker 2018, eq. 13), slowed where the bank stands higher than the river is deep.
        if(klat>0) for(int k=0;k<N;k++){ int i=order[k], r=recv[i], u=don[i]; double A=q[i]/P0;
            if(r<0||u<0||ocean[i]||A<alat*1e6||snew[i]>h[i]+0.5) continue;
            int ix=i%nx, iy=i/nx, ax=ix-u%nx, ay=iy-u/nx, bx=r%nx-ix, by=r/nx-iy, cr=ax*by-ay*bx, sx, sy;
            double bend=atan2(fabs((double)cr),(double)(ax*bx+ay*by)); if(bend<0.25)bend=0.25;
            if(cr>0 || (cr==0 && rnd(RI(i),salt+17u)<0.5)){ sx=by; sy=-bx; } else { sx=-by; sy=bx; }   // left or right bank
            int x=ix+sx, y=iy+sy; if(x<1||y<1||x>=nx-1||y>=ny-1) continue; int j=y*nx+x;
            double Hb=h[j]-h[i]; if(ocean[j]||Hb<0.1) continue;
            double S=(h[i]-(ocean[r]?sea:h[r]))/dist[i]; if(S<1e-4)S=1e-4;
            double Kb=sed[j]>1.0?KS(K[j]):K[j], depth=0.5*pow(A/1e6,0.3);
            double f=klat*Kb*pow(A,m)*S*sqrt(A/1e6)*bend*dt/dx*(depth<Hb?depth/Hb:1.0);
            if(f>1)f=1;
            double dz=f*Hb; h[j]-=dz; sed[j]=sed[j]>dz?(float)(sed[j]-dz):0; ero[i]+=(float)dz; }
        // ---- slope failure, on the steepest facet so that no direction is favoured
        for(int k=0;k<N;k++){ int i=order[k]; if(recv[i]<0||ocean[i])continue;
            double z3[9]; z3[4]=h[i];
            for(int j=0;j<8;j++){ int n=i+oy[j]*nx+ox[j]; z3[4+oy[j]*3+ox[j]]=(ocean[n]&&h[n]<sea)?sea:h[n]; }
            double lim=facet_limit(z3,4,3,dx,Sc[i]);
            if(h[i]>lim){ double e=h[i]-lim; ero[i]+=(float)e; sed[i]=sed[i]>e?(float)(sed[i]-e):0; h[i]=lim; } }
        for(int i=0;i<N;i++) surf[i]=(lake[i]&&snew[i]>h[i])?snew[i]:h[i];
        // ---- sediment
        memset(qs,0,N*sizeof(double)); memset(msrc,0,N*sizeof(double));
        for(int k=N-1;k>=0;k--){ int i=order[k]; int r=recv[i]; if(ocean[i]||r<0)continue;
            double load=qs[i]+ero[i]*cell/dt, d=0, mx=load*dt/cell;
            if(surf[i]>h[i]+1e-3){                                           // a lake fills from where the river enters it, as a
                double A=q[i]/P0, V=load*dt, room=0; int nl=1; list[0]=i;    // delta as wide as the river's floodplain: filling
                int bx=r%nx-i%nx, by=r/nx-i/nx, ix=i%nx, iy=i/nx;            // only the river's own line of cells would build a
                int W=FPW(A); if(W>wmax)W=wmax;                              // causeway that later stands as pillars in the valley
                for(int sgn=-1;sgn<=1;sgn+=2) for(int w2=1;w2<=W;w2++){ int x=ix+sgn*w2*by, y=iy-sgn*w2*bx;
                    if(x<1||y<1||x>=nx-1||y>=ny-1)break; int j=y*nx+x; if(ocean[j]||surf[j]<=h[j]+1e-3)break; list[nl++]=j; }
                for(int w2=0;w2<nl;w2++) room+=(surf[list[w2]]-h[list[w2]])*cell;
                double own=surf[i]-h[i]; if(own*cell>V)own=V/cell;           // the river's own line first, so it keeps a graded path
                h[i]+=own; sed[i]+=(float)own; V-=own*cell; room-=own*cell;  // through the lake; what is left spreads sideways
                double fr=(room>0&&V>0)?(V<room?V/room:1.0):0.0;
                for(int w2=1;w2<nl;w2++){ int j=list[w2]; double f=(surf[j]-h[j])*fr; h[j]+=f; sed[j]+=(float)f; own+=f; }
                d=own; }
            else if(G>0){ double hr=ocean[r]?sea:h[r]; double sl=(h[i]-hr)/dist[i];
                if(sl<Sdep){ d=G*load/(qn[i]/P0)*dt; if(d>mx)d=mx; double room=(Sdep-sl)*dist[i]; if(d>room)d=room; }
                if(d>0){ double A=q[i]/P0;
                    if(klat>0 && A>=alat*1e6){                             // spread over the valley floor beside the river
                        int bx=r%nx-i%nx, by=r/nx-i/nx, ix=i%nx, iy=i/nx, nl=1; list[0]=i;
                        double top=h[i]+d+0.5*pow(A/1e6,0.3); int W=FPW(A); if(W>wmax)W=wmax;
                        for(int sgn=-1;sgn<=1;sgn+=2) for(int s=1;s<=W;s++){ int x=ix+sgn*s*by, y=iy-sgn*s*bx;
                            if(x<1||y<1||x>=nx-1||y>=ny-1)break; int j=y*nx+x; if(ocean[j]||h[j]>top||surf[j]>h[j]+1e-3)break; list[nl++]=j; }
                        for(int s=0;s<nl;s++){ h[list[s]]+=d/nl; sed[list[s]]+=(float)(d/nl); } }
                    else { h[i]+=d; sed[i]+=(float)d; } } }
            load-=d*cell/dt; if(load<0)load=0;
            if(ocean[r]) msrc[r]+=load*(bload>0?pow(q[i]/qn[i],bload):1.0); else qs[r]+=load; }
        // ---- the sea: river sediment builds out from each mouth, filling low water first and wandering as it goes
        // kept[c] scales the share by the coast the river meets: near-tideless sheltered seas keep their river's sand at the
        // mouth and build deltas (Ebro, Rhone, Po); strong tides flush it out to sea and leave an estuary (Gironde, Severn).
        for(int c=0;c<N;c++){ if(msrc[c]<=0)continue; double kc=keep*kept[c]; if(kc>1)kc=1; double V=msrc[c]*dt*kc; int cur=c; double top=sea+0.3; unsigned rs=RI(c)*2654435761u+salt*40503u;
            for(int step=0; step<walk && V>0; step++){
                // the tide keeps a strait open: sand never builds dry land where it would cut the water behind from the sea
                int rim=(cur%nx==0||cur%nx==nx-1||cur/nx==0||cur/nx==ny-1);   // a mouth on the raster's rim has no ring of neighbours to check
                double room=(top>sea && !rim && splits_water(h,cur,nx,sea)?sea-2.0:top)-h[cur]; if(room>0){ double lay=room<6.0?room:6.0; double f=lay*cell; if(f>V)f=V; h[cur]+=f/cell; sed[cur]+=(float)(f/cell); V-=f; }
                if(V<=0)break;
                int cx=cur%nx, cy=cur/nx, bn=-1; double bw=0;
                for(int k=0;k<8;k++){ int x=cx+ox[k], y=cy+oy[k]; if(x<1||y<1||x>=nx-1||y>=ny-1)continue; int j=y*nx+x; if(h[j]>=top)continue;
                    rs=rs*1664525u+1013904223u; double wgt=(top-h[j])*(0.3+((rs>>8)&0xffff)/65535.0); if(wgt>bw){bw=wgt;bn=j;} }
                if(bn<0)break; cur=bn; } }
        // ---- the shore. Waves drive loose sediment towards an equilibrium profile: a berm on the first land cells, and a
        // shoreface that deepens as dean * distance^(2/3) (Dean 1991) down to the closure depth. Moving sediment down the
        // differences from that profile spreads it along the coast and carries shelf sand up onto beaches.
        if(kcoast>0 && kw>0){
            for(int i=0;i<N;i++) wet[i]=ocean[i] && h[i]<sea;
            double reach=pow(closure/dean,1.5);
            shore_distance(wet,D,nx,ny,dx,reach+dx);
            int na=0;
            for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x;
                if(wet[i]){ if(D[i]>reach)continue; zeq[i]=(float)(sea-dean*pow(D[i]+0.5*dx,2.0/3.0)); }
                else { if(D[i]>dx || surf[i]>h[i]+1e-3)continue; zeq[i]=(float)(sea+berm*(0.4+0.6*expo[i])); }
                act[na++]=i; D[i]=-1; }                                  // D<0 marks the active cells from here on
            for(int sub=0; sub<24; sub++) for(int a=0;a<na;a++){ int i=act[a];
                int nb[2]={i+1,i+nx};
                for(int k=0;k<2;k++){ int j=nb[k]; if(D[j]>=0)continue;
                    double kap=kcoast*(0.1+0.45*(expo[i]+expo[j]));
                    double F=kap*((h[i]-zeq[i])-(h[j]-zeq[j]));
                    if(F>0){ if(F>sed[i])F=sed[i]; } else { if(-F>sed[j])F=-sed[j]; }
                    h[i]-=F; sed[i]-=(float)F; h[j]+=F; sed[j]+=(float)F; } } }
        // ---- waves: an exposed shore is undermined until it falls, leaving a platform just below the sea.
        // kw is how fast a fully exposed cliff of reference rock retreats, in metres a year. A beach at the foot first
        // sharpens the attack, then smothers it: (1 + 2b/b0) exp(-b/b0) for b metres of sand (after Limber and Murray 2011).
        // A share csand of the fallen cliff stays as sand at its foot.
        // With wsub > 1 the pass is split into up to wsub sub-passes, and a cell that falls counts as sea in the next one, so a
        // soft cliff can retreat up to wsub cells in one step instead of one (8 m cells capped retreat at 8 m a step). The
        // number of sub-passes is the fewest that keep each under one cell; wsub <= 1 is the original single pass exactly.
        if(kw>0){ int ns=1;
            if(wsub>1){ double rmax=0; for(int i=0;i<N;i++){ if(ocean[i])continue; double Ke=(sed[i]>0.3 && Ksed>K[i])?Ksed:K[i]; double r=kw*expo[i]*(Ke/Kref)*1.22*dt/dx; if(r>rmax)rmax=r; }
                ns=(int)ceil(rmax); if(ns<1)ns=1; if(ns>wsub)ns=wsub; }
            double dts=dt/ns;
            for(int sp=0; sp<ns; sp++){ if(ns>1) memset(fell,0,N);
            for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x;
            double Ke=(sed[i]>0.3 && Ksed>K[i])?Ksed:K[i];                    // waves cut loose deposits at Ksed
            if(ocean[i]){ if(h[i]>sea-10 && h[i]<sea && expo[i]>0.3 && sed[i]<0.5){ h[i]-=0.1*kw*expo[i]*(Ke/Kref)*dts; if(h[i]<sea-10)h[i]=sea-10; } continue; }
            int nb[4]={i-1,i+1,i-nx,i+nx}, nw=0; double b=0;
            for(int k=0;k<4;k++) if(ocean[nb[k]] && h[nb[k]]<sea){ nw++; b+=sed[nb[k]]; }
            if(!nw) continue;
            b/=nw; double g=(1+2*b/b0)*exp(-b/b0);
            wave[i]+=(float)(kw*expo[i]*(Ke/Kref)*g*dts/dx);
            if(wave[i]>=1){ double ex=wave[i]-1; wave[i]=0; if(h[i]>sea-2){ double s=csand*(h[i]-(sea-2)); if(s>2.5)s=2.5; h[i]=sea-2+s; sed[i]=(float)s; }
                if(ns>1 && h[i]<sea){ fell[i]=1; for(int k=0;k<4;k++) if(!ocean[nb[k]] && wave[nb[k]]<ex) wave[nb[k]]=(float)ex; } } }   // the rest of the attack passes to the ground behind
            if(ns>1) for(int i=0;i<N;i++) if(fell[i]) ocean[i]=1; } }
        // ---- soil creep
        // ==== grid grain (PROPOSAL): isotropic creep, only with grain bits 1 or 2; grain = 0 takes the original code below
        if(kd>0 && (grain&3)){
            int iso=grain&1, nine=(grain&2)?1:0;
            double wa=nine?2.0/3.0:1.0, wd=nine?1.0/6.0:0.0;              // diagonal: 1/3 of the diagonal Laplacian (/2 dx2)
            double fmax=nlc>0?1.0/(1.0-0.95*0.95):1.0, D=kd*fmax*dt/cell*(4*wa+4*wd); int ns=(int)ceil(D/0.8); if(ns<1)ns=1; double sdt=dt/ns;
            #define HV(j) ((ocean[j]&&tmp[j]<sea)?sea:tmp[j])
            for(int sub=0; sub<ns; sub++){ memcpy(tmp,h,N*sizeof(double)); memset(qs,0,N*sizeof(double));
                for(int y=0;y<ny;y++) for(int x=0;x<nx;x++){ int i=y*nx+x;
                    // neighbours: E, S (sides); SE, SW (diagonals) - each edge once
                    for(int k=0;k<4;k++){ int jx, jy;
                        if(k==0){jx=x+1;jy=y;} else if(k==1){jx=x;jy=y+1;} else if(k==2){if(!nine)break; jx=x+1;jy=y+1;} else {jx=x-1;jy=y+1;}
                        if(jx<0||jx>=nx||jy>=ny) continue; int j=jy*nx+jx; if(ocean[i]&&ocean[j])continue;
                        double hi=HV(i), hj=HV(j), L=(k<2)?dx:1.41421356*dx, S=(hi-hj)/L, g=1.0;
                        if(nlc>0){ double Sm=fabs(S);
                            if(iso){ double c=0;                                 // the cross-slope at the edge's middle
                                if(k==0){ if(y>0&&y<ny-1) c=(HV(i+nx)-HV(i-nx)+HV(j+nx)-HV(j-nx))/(4*dx); }
                                else if(k==1){ if(x>0&&x<nx-1) c=(HV(i+1)-HV(i-1)+HV(j+1)-HV(j-1))/(4*dx); }
                                else if(k==2){ c=(HV(i+1)-HV(i+nx))/(1.41421356*dx); }
                                else { c=(HV(i-1)-HV(i+nx))/(1.41421356*dx); }
                                Sm=sqrt(S*S+c*c); }
                            double sc=nlc*0.5*(Sc[i]+Sc[j]), r=Sm/sc; if(r>0.95)r=0.95; g=1.0/(1.0-r*r); }
                        double F=(k<2?wa:wd)*kd*g*(hi-hj)/(dx*dx)*sdt;           // m of height moved from i to j
                        qs[i]-=F; qs[j]+=F; } }
                for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x; if(!ocean[i]) h[i]=tmp[i]+qs[i]; } }
            #undef HV
        }
        // ==== end grid grain
        else if(kd>0 && nlc>0){                                     // nonlinear creep, flux form, explicit sub-steps
            double fmax=1.0/(1.0-0.95*0.95), D=kd*fmax*dt/cell; int ns=(int)ceil(D/0.2); if(ns<1)ns=1; double sdt=dt/ns;
            for(int sub=0; sub<ns; sub++){ memcpy(tmp,h,N*sizeof(double)); memset(qs,0,N*sizeof(double));
                for(int y=0;y<ny;y++) for(int x=0;x<nx;x++){ int i=y*nx+x;
                    for(int k=0;k<2;k++){ if(k==0 ? x+1>=nx : y+1>=ny) continue; int j=k==0 ? i+1 : i+nx; if(ocean[i]&&ocean[j])continue;
                        double hi=(ocean[i]&&tmp[i]<sea)?sea:tmp[i], hj=(ocean[j]&&tmp[j]<sea)?sea:tmp[j], S=(hi-hj)/dx;
                        double sc=nlc*0.5*(Sc[i]+Sc[j]), r=fabs(S)/sc; if(r>0.95)r=0.95;
                        double F=kd*S/(1.0-r*r)*sdt/dx;                    // m of height moved from i to j, per unit cell width
                        qs[i]-=F; qs[j]+=F; } }
                for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x; if(!ocean[i]) h[i]=tmp[i]+qs[i]; } } }   // the rim stays, as in linear creep
        // (explicit, so split into sub-steps where kd dt / dx2 passes 0.2: fine cells, as at 8 m, would otherwise blow up;
        // at 64 m and coarser one sub-step is taken, exactly as before)
        else if(kd>0){ double c=kd*dt/cell; int ns=(int)ceil(c/0.2); if(ns<1)ns=1; c/=ns;
            for(int sub=0; sub<ns; sub++){ memcpy(tmp,h,N*sizeof(double));
            for(int y=1;y<ny-1;y++) for(int x=1;x<nx-1;x++){ int i=y*nx+x; if(ocean[i])continue; double s=0;
                int nb[4]={i-1,i+1,i-nx,i+nx}; for(int k=0;k<4;k++){ double v=tmp[nb[k]]; if(ocean[nb[k]]&&v<sea)v=sea; s+=v; }
                h[i]=tmp[i]+c*(s-4*tmp[i]); } } }
    }
    memcpy(q_out,q,N*sizeof(double)); memcpy(surf_out,surf,N*sizeof(double)); memcpy(ocean_out,ocean,N); memcpy(recv_out,recv,N*sizeof(int));
    free(recv);free(order);free(parent);free(don);free(act);free(state);free(ocean);free(wet);free(lake);free(dist);free(ero);free(D);free(zeq);
    free(surf);free(snew);free(q);free(qs);free(msrc);free(tmp);free(qn);free(hp);free(qm);free(list);free(fell);
    #undef RI
    #undef FPW
}
