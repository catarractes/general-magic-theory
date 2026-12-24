// 3D. fields b[3],P[3],f,g(=f_t). mode 1: antisym tensor (dual b, aux e). mode 0: single-component scalar in b[2]
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NF 8
int N;float *Y,*K,*T0,*S,*SP,*EE;double h,p,c,M2=6.25;int mode;float *WL,*DG;double Gm,zs;
#define I(i,j,k) (((size_t)(i)*N+(j))*N+(k))
#define Q(A,n) ((A)+(size_t)(n)*N*N*N)
static inline float pw(float x,float a){return expf(a*logf(x));}
void rhs(float*y,float*d){size_t n3=(size_t)N*N*N;float q=.5f/h,h2=1/(h*h);
 float*b0=Q(y,0),*b1=Q(y,1),*b2=Q(y,2),*p0=Q(y,3),*p1=Q(y,4),*p2=Q(y,5),*f=Q(y,6),*g=Q(y,7);
 float*e0=Q(EE,0),*e1=Q(EE,1),*e2=Q(EE,2),*U=Q(EE,3),*dv=Q(EE,4);size_t X=(size_t)N*N,Yy=N;
 #pragma omp parallel for
 for(int i=1;i<N-1;i++)for(int j=1;j<N-1;j++)for(int k=1;k<N-1;k++){size_t s=I(i,j,k);
  float B=b0[s]*b0[s]+b1[s]*b1[s]+b2[s]*b2[s],E=0;
  if(mode){float c0=q*(p2[s+Yy]-p2[s-Yy]-p1[s+1]+p1[s-1]),c1=q*(p0[s+1]-p0[s-1]-p2[s+X]+p2[s-X]),c2=q*(p1[s+X]-p1[s-X]-p0[s+Yy]+p0[s-Yy]);
   float C=sqrtf(c0*c0+c1*c1+c2*c2),u=1;float ee=0;
   for(int it=0;it<6;it++){float x=B-ee*ee;if(x<-.9f)x=-.9f;u=pw(1+x,p-1)+2*c*M2*(f[s]+WL[s]+c*x);ee=.5f*(ee+C/u);if(it==0)ee=C/u;}
   E=ee*ee;float x=B-E;u=pw(1+x,p-1)+2*c*M2*(f[s]+WL[s]+c*x);e0[s]=-c0/u;e1[s]=-c1/u;e2[s]=-c2/u;U[s]=u;
   dv[s]=q*(b0[s+X]-b0[s-X]+b1[s+Yy]-b1[s-Yy]+b2[s+1]-b2[s-1]);}
  else U[s]=pw(1+B,p-1)+2*c*M2*(f[s]+c*B);
  float x=B-E;
  Q(d,6)[s]=g[s]-SP[s]*f[s];Q(d,7)[s]=h2*(f[s+X]+f[s-X]+f[s+Yy]+f[s-Yy]+f[s+1]+f[s-1]-6*f[s])-M2*(f[s]+c*x)-(SP[s]+DG[s])*g[s];}
 #pragma omp parallel for
 for(int i=2;i<N-2;i++)for(int j=2;j<N-2;j++)for(int k=2;k<N-2;k++){size_t s=I(i,j,k);float sp=SP[s];
  if(mode){
   Q(d,0)[s]=p0[s]-q*(e2[s+Yy]-e2[s-Yy]-e1[s+1]+e1[s-1])-sp*b0[s];
   Q(d,1)[s]=p1[s]-q*(e0[s+1]-e0[s-1]-e2[s+X]+e2[s-X])-sp*b1[s];
   Q(d,2)[s]=p2[s]-q*(e1[s+X]-e1[s-X]-e0[s+Yy]+e0[s-Yy])-sp*b2[s];
   Q(d,3)[s]=q*(dv[s+X]-dv[s-X])-U[s]*b0[s]-sp*p0[s];Q(d,4)[s]=q*(dv[s+Yy]-dv[s-Yy])-U[s]*b1[s]-sp*p1[s];Q(d,5)[s]=q*(dv[s+1]-dv[s-1])-U[s]*b2[s]-sp*p2[s];
   for(int m=0;m<6;m++){float*z=Q(y,m);Q(d,m)[s]+=.01f*(z[s+X]+z[s-X]+z[s+Yy]+z[s-Yy]+z[s+1]+z[s-1]-6*z[s])*(0)
     -.004f*((z[s+2*X]+z[s-2*X]+z[s+2*Yy]+z[s-2*Yy]+z[s+2]+z[s-2])-4*(z[s+X]+z[s-X]+z[s+Yy]+z[s-Yy]+z[s+1]+z[s-1])+18*z[s]);}
  }else{Q(d,2)[s]=p2[s]-sp*b2[s];Q(d,5)[s]=h2*(b2[s+X]+b2[s-X]+b2[s+Yy]+b2[s-Yy]+b2[s+1]+b2[s-1]-6*b2[s])-U[s]*b2[s]-sp*p2[s];}}
}
int main(int n_,char**v){mode=atoi(v[1]);p=atof(v[2]);c=atof(v[3]);double A=atof(v[4]),R=atof(v[5]),ell=atof(v[6]),noise=atof(v[7]);int pol=atoi(v[8]);double T=atof(v[9]);N=atoi(v[10]);h=atof(v[11]);double dt=.18;
 size_t n3=(size_t)N*N*N,n=n3*NF;Y=calloc(n,4);K=calloc(n,4);T0=calloc(n,4);S=calloc(n,4);SP=calloc(n3,4);EE=calloc(5*n3,4);WL=calloc(n3,4);DG=calloc(n3,4);Gm=atof(v[13]);zs=atof(v[14]);double cw=atof(v[12]);srand(1);
 double L=N*h/2;for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++){double x=(i-N/2+.5)*h,y=(j-N/2+.5)*h,z=(k-N/2+.5)*h,r=sqrt(x*x+y*y+z*z);size_t s=I(i,j,k);{double q=.5*(1-tanh((sqrt(x*x+y*y+(z+zs)*(z+zs))-6.)/.8));WL[s]=cw/c*q;DG[s]=Gm*q;}
  double t=r-(L-4);SP[s]=t>0?fmin(.06*t*t,2.):0;double zz=z-4.5;double q=A*exp(-(x*x*ell*ell+(y*y)/ell+(zz*zz)/ell)/R/R);q*=1+noise*(sin(1.3*x+.4)*cos(1.1*y+1)+sin(.9*z+1.7*y+.3)+.5*x/R);
  if(pol==0||!mode)Q(Y,2)[s]=q;else{Q(Y,0)[s]=q;Q(Y,4)[s]=.85*q;}
  Q(Y,6)[s]=-c*q*q*(pol?1:.5);}
 long nt=T/dt;double E0=0,AB=0;
 for(long it=0;it<=nt;it++){if(it%(nt/8)==0){rhs(Y,K);double E=0,Ec=0,in_=0,q2[3]={0},w=0,mx=0,fm=0,um=9,D[3]={0},Pz=0;
   for(int i=3;i<N-3;i++)for(int j=3;j<N-3;j++)for(int k=3;k<N-3;k++){size_t s=I(i,j,k);double x=(i-N/2+.5)*h,y=(j-N/2+.5)*h,z=(k-N/2+.5)*h,r=sqrt(x*x+y*y+z*z);if(r>L-4)continue;
    double B=0,P=0;for(int m=0;m<3;m++){B+=Q(Y,m)[s]*Q(Y,m)[s];P+=Q(Y,m+3)[s]*Q(Y,m+3)[s];}double e2=0,gr=0;
    if(mode){e2=pow(Q(EE,0)[s],2)+pow(Q(EE,1)[s],2)+pow(Q(EE,2)[s],2);gr=pow(Q(EE,4)[s],2);}else{float*b=Q(Y,2);gr=(pow(b[s+N*N]-b[s-N*N],2)+pow(b[s+N]-b[s-N],2)+pow(b[s+1]-b[s-1],2))/4/h/h;}
    float*f=Q(Y,6);double gf=(pow(f[s+N*N]-f[s-N*N],2)+pow(f[s+N]-f[s-N],2)+pow(f[s+1]-f[s-1],2))/4/h/h;
    double X=B-e2,hh=f[s]+c*X,dens=.5*P+.5*gr+e2*Q(EE,3)[s]+(pow(1+X,p)-1)/2/p+.5*M2*hh*hh+.5*gf+.5*pow(Q(Y,7)[s],2);E+=dens;w+=dens*z;if(WL[s]*c/cw>.5)in_+=dens;q2[0]+=dens*x*x;q2[1]+=dens*y*y;q2[2]+=dens*z*z;if(B>mx)mx=B;if(f[s]<fm)fm=f[s];if(Q(EE,3)[s]<um)um=Q(EE,3)[s];for(int m=0;m<3;m++)D[m]+=Q(Y,m)[s]*Q(Y,m)[s]+Q(Y,m+3)[s]*Q(Y,m+3)[s];
   }
   if(it==0)E0=E;double t=D[0]+D[1]+D[2];printf("t%.0f E/E0 %.3f in-target %.3f absorbed %.4f zc %.2f shape x/z %.3f y/z %.3f |b| %.2f phi_min %.3f m2min %.2f pol %.2f %.2f %.2f\n",it*dt,E/E0,in_/E0,AB/E0,w/E,sqrt(q2[0]/q2[2]),sqrt(q2[1]/q2[2]),sqrt(mx),fm,um,D[0]/t,D[1]/t,D[2]/t);fflush(stdout);if(E!=E||E<.02*E0)break;}
  {double z_=0;
#pragma omp parallel for reduction(+:z_)
for(size_t s=0;s<n3;s++)z_+=DG[s]*Q(Y,7)[s]*Q(Y,7)[s];AB+=z_*dt;}
  memcpy(T0,Y,n*4);memcpy(S,Y,n*4);double a[4]={.5,.5,1,0},w[4]={1/6.,1/3.,1/3.,1/6.};
  for(int r=0;r<4;r++){rhs(Y,K);
   #pragma omp parallel for
   for(size_t s=0;s<n;s++){S[s]+=(float)(w[r]*dt)*K[s];if(r<3)Y[s]=T0[s]+(float)(a[r]*dt)*K[s];}}
  memcpy(Y,S,n*4);
 }
}
