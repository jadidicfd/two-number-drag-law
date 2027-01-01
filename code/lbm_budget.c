
/* D3Q19 two-relaxation-time lattice Boltzmann (magic number 3/16), voxel walls half-way between nodes, constant body force along x.
   Populations are deviations from rest (rho0 = 1). Single precision, pull scheme, ghost layers for the periodic box.
   budget() adds up the time means needed for the energy balance: u, the strain rate S from the non-equilibrium moments, S:S and nu_t S:S. */
#include <math.h>
#include <string.h>
#define Q 19
static const int CX[Q]={0,1,-1,0,0,0,0,1,-1,1,-1,1,-1,1,-1,0,0,0,0};
static const int CY[Q]={0,0,0,1,-1,0,0,1,-1,-1,1,0,0,0,0,1,-1,1,-1};
static const int CZ[Q]={0,0,0,0,0,1,-1,0,0,0,0,1,-1,-1,1,1,-1,-1,1};
#define W0 (1.f/3)
#define W1 (1.f/18)
#define W2 (1.f/36)
#define ID(x,y,z) (((long)(x)*(ny+2)+(y))*(nz+2)+(z))
static void ghosts(float*f,int nx,int ny,int nz){
  const long M=(long)(nx+2)*(ny+2)*(nz+2);
  #pragma omp parallel for schedule(static)
  for(int i=1;i<Q;i++){ float*a=f+i*M;
    for(int x=1;x<=nx;x++)for(int y=1;y<=ny;y++){ a[ID(x,y,0)]=a[ID(x,y,nz)]; a[ID(x,y,nz+1)]=a[ID(x,y,1)]; }
    for(int x=1;x<=nx;x++){ memcpy(a+ID(x,0,0),a+ID(x,ny,0),4*(nz+2)); memcpy(a+ID(x,ny+1,0),a+ID(x,1,0),4*(nz+2)); }
    memcpy(a+ID(0,0,0),a+ID(nx,0,0),4L*(ny+2)*(nz+2)); memcpy(a+ID(nx+1,0,0),a+ID(1,0,0),4L*(ny+2)*(nz+2)); }
}
void steps(float*restrict f,float*restrict h,const float*restrict fl,int nx,int ny,int nz,int n,double Gd,double nu,double cs,int inert){
  const long M=(long)(nx+2)*(ny+2)*(nz+2); const float G=Gd, tau0=3*nu+.5, L=3.f/16, I=inert; 
  const float K=18*sqrtf(2.f)*cs*cs;
  float*a=f,*b=h;
  for(int s=0;s<n;s++){ ghosts(a,nx,ny,nz);
    #pragma omp parallel for collapse(2) schedule(static)
    for(int x=1;x<=nx;x++)for(int y=1;y<=ny;y++){
      const float*p[Q]; float*o[Q]; for(int i=0;i<Q;i++){ p[i]=a+i*M+ID(x-CX[i],y-CY[i],-CZ[i]); o[i]=b+i*M+ID(x,y,0); }
      const float*m=fl+ID(x,y,0);
      #pragma omp simd
      for(int z=1;z<=nz;z++){
        float g[Q]; for(int i=0;i<Q;i++) g[i]=p[i][z];
        float r=0,ux=.5f*G,uy=0,uz=0;
        for(int i=0;i<Q;i++){ r+=g[i]; ux+=CX[i]*g[i]; uy+=CY[i]*g[i]; uz+=CZ[i]*g[i]; }
        const float uu=1.5f*(ux*ux+uy*uy+uz*uz); float e[Q],c[Q];
        for(int i=0;i<Q;i++){ const float w=i==0?W0:(i<7?W1:W2); c[i]=CX[i]*ux+CY[i]*uy+CZ[i]*uz; e[i]=w*(r+I*(4.5f*c[i]*c[i]-uu)); }
        float tp=tau0;
        if(cs>0){ float xx=0,yy=0,zz=0,xy=0,xz=0,yz=0;
          for(int i=1;i<Q;i++){ const float q=g[i]-e[i]; xx+=CX[i]*CX[i]*q; yy+=CY[i]*CY[i]*q; zz+=CZ[i]*CZ[i]*q; xy+=CX[i]*CY[i]*q; xz+=CX[i]*CZ[i]*q; yz+=CY[i]*CZ[i]*q; }
          tp=.5f*tau0+.5f*sqrtf(tau0*tau0+K*sqrtf(xx*xx+yy*yy+zz*zz+2*(xy*xy+xz*xz+yz*yz))); }
        const float wp=1/tp, wm=1/(.5f+L/(tp-.5f)), k=m[z], bk=1-k;
        o[0][z]=k*(g[0]-wp*(g[0]-e[0])-(1-.5f*wp)*W0*3*ux*G*I)+bk*g[0];
        for(int i=1;i<Q;i+=2){ const float w=i<7?W1:W2, cg=CX[i]*G;
          const float P=.5f*(g[i]+g[i+1]), N=.5f*(g[i]-g[i+1]);
          const float pp=P-wp*(P-e[i])+(1-.5f*wp)*w*(9*c[i]*cg-3*ux*G)*I, nn=N-wm*(N-w*3*c[i])+(1-.5f*wm)*w*3*cg;
          o[i][z]=k*(pp+nn)+bk*g[i+1]; o[i+1][z]=k*(pp-nn)+bk*g[i]; }
      } }
    float*t=a;a=b;b=t; }
}
/* n must be even above, so the state is back in f. acc: 11 arrays (u 3, S 6, S:S, 2 nu_t S:S) in double, no ghosts; returns the box-mean u_x */
/* Adds to acc, for every fluid node: u (0-2), strain rate from the populations Sm (3-8), strain rate from central differences Sf (9-14, u = 0 at the wall half-way
   between fluid and solid nodes), Sm:Sm (15), Sf:Sf (16), Sm:Sf (17) and the model part 2 nu_t Sm:Sf (18). The viscous stress is 2 rho nu Sm, so 2 nu Sm:Sf is the work it does. */
double budget(float*f,const float*fl,float*w,int nx,int ny,int nz,double Gd,double nu,double cs,int inert,double*acc){
  const long M=(long)(nx+2)*(ny+2)*(nz+2), V=(long)nx*ny*nz; const double G=Gd,tau0=3*nu+.5,I=inert,K=18*sqrt(2.)*cs*cs; double U=0; ghosts(f,nx,ny,nz);
  #pragma omp parallel for collapse(2) reduction(+:U) schedule(static)
  for(int x=1;x<=nx;x++)for(int y=1;y<=ny;y++)for(int z=1;z<=nz;z++){ const long j=((long)(x-1)*ny+y-1)*nz+z-1; if(fl[ID(x,y,z)]<.5f){ for(int k=0;k<10;k++) w[k*V+j]=0; continue; }
    double g[Q],r=0,ux=.5*G,uy=0,uz=0; for(int i=0;i<Q;i++){ g[i]=f[i*M+ID(x-CX[i],y-CY[i],z-CZ[i])]; r+=g[i]; ux+=CX[i]*g[i]; uy+=CY[i]*g[i]; uz+=CZ[i]*g[i]; }
    const double uu=1.5*(ux*ux+uy*uy+uz*uz); double p[6]={0};
    for(int i=0;i<Q;i++){ const double we=i==0?1./3:(i<7?1./18:1./36),c=CX[i]*ux+CY[i]*uy+CZ[i]*uz,q=g[i]-we*(r+I*(4.5*c*c-uu));
      p[0]+=CX[i]*CX[i]*q;p[1]+=CY[i]*CY[i]*q;p[2]+=CZ[i]*CZ[i]*q;p[3]+=CX[i]*CY[i]*q;p[4]+=CX[i]*CZ[i]*q;p[5]+=CY[i]*CZ[i]*q; }
    double tp=tau0; if(cs>0) tp=.5*tau0+.5*sqrt(tau0*tau0+K*sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]+2*(p[3]*p[3]+p[4]*p[4]+p[5]*p[5])));
    p[0]+=I*ux*G; p[3]+=I*.5*uy*G; p[4]+=I*.5*uz*G; w[j]=ux; w[V+j]=uy; w[2*V+j]=uz; w[9*V+j]=2*(tp-tau0)/3; for(int k=0;k<6;k++) w[(3+k)*V+j]=-1.5/tp*p[k]; U+=ux; }
  #define F(x,y,z) (((long)(x)*ny+(y))*nz+(z))
  #pragma omp parallel for collapse(2) schedule(static)
  for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){ if(fl[ID(x+1,y+1,z+1)]<.5f) continue; const long j=F(x,y,z);
    const long pj[3]={F((x+1)%nx,y,z),F(x,(y+1)%ny,z),F(x,y,(z+1)%nz)}, mj[3]={F((x+nx-1)%nx,y,z),F(x,(y+ny-1)%ny,z),F(x,y,(z+nz-1)%nz)}; double g[3][3];
    #define FL(k) (fl[ID((k)/((long)ny*nz)+1,((k)/nz)%ny+1,(k)%nz+1)]>.5f)
    for(int a=0;a<3;a++){ const int fp=FL(pj[a]),fm=FL(mj[a]); for(int c=0;c<3;c++){ const double q=w[c*V+j]; g[c][a]=.5*((fp?w[c*V+pj[a]]:-q)-(fm?w[c*V+mj[a]]:-q)); } }
    const double s[6]={g[0][0],g[1][1],g[2][2],.5*(g[0][1]+g[1][0]),.5*(g[0][2]+g[2][0]),.5*(g[1][2]+g[2][1])}; double mm=0,ff=0,mf=0;
    for(int k=0;k<6;k++){ const double m=w[(3+k)*V+j],h=k<3?1:2; mm+=h*m*m; ff+=h*s[k]*s[k]; mf+=h*m*s[k]; acc[(3+k)*V+j]+=m; acc[(9+k)*V+j]+=s[k]; }
    for(int k=0;k<3;k++) acc[k*V+j]+=w[k*V+j]; acc[15*V+j]+=mm; acc[16*V+j]+=ff; acc[17*V+j]+=mf; acc[18*V+j]+=w[9*V+j]*mf; }
  return U/V; }
