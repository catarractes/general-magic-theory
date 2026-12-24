// axisymmetric (rho,z). a-lump with companion f, external static barrier phi_b(z)=H exp(-(z/d)^2)*[1+osc]. p=.5,F=1
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define NR 80
#define NZ 400
static double a[NR+2][NZ+2],b[NR+2][NZ+2],f[NR+2][NZ+2],w[NR+2][NZ+2],s[NR+2][NZ+2];
int main(int n_,char**v){double v0=atof(v[1]),H=atof(v[2]),W=atof(v[3]),T=atof(v[4]),z0=atof(v[5]);double A=2.3,R=4.2,om=atof(v[6]),M2=6.25,c=.1,d=1.0,h=.25,dt=.08;
double g=1/sqrt(1-v0*v0);
for(int i=1;i<=NR;i++)for(int j=1;j<=NZ;j++){double r=(i-.5)*h,z=(j-NZ/2-.5)*h,x=z-z0,e=A*exp(-(r*r+g*g*x*x)/R/R),ph=-om*g*v0*x;
 a[i][j]=e*cos(ph);b[i][j]=2*g*g*x*v0/R/R*e*cos(ph)-om*g*e*sin(ph);double q=a[i][j];f[i][j]=-c*q*q;w[i][j]=-2*c*q*b[i][j];
 double y=0,t1=r-15,t2=fabs(z)-43;if(t1>0)y+=.02*t1*t1;if(t2>0)y+=.02*t2*t2;s[i][j]=y;}
long n=T/dt;double E0=0;
for(long k=0;k<=n;k++){double t=k*dt;double os=W>0?cos(W*t):1;
 if(k==0||k==n||k%(n/4)==0){double E=0,L=0,Rr=0,zc=0;for(int i=1;i<NR;i++)for(int j=2;j<NZ;j++){double r=(i-.5)*h,z=(j-NZ/2-.5)*h,q=a[i][j];
  double az=(a[i][j+1]-a[i][j-1])/2/h,ar=(a[i+1][j]-(i>1?a[i-1][j]:a[1][j]))/2/h,fz=(f[i][j+1]-f[i][j-1])/2/h,hh=f[i][j]+c*q*q;
  double e=(.5*(b[i][j]*b[i][j]+w[i][j]*w[i][j]+az*az+ar*ar+fz*fz)+sqrt(1+q*q)-1+.5*M2*hh*hh)*2*M_PI*r*h*h;
  if(r<14&&fabs(z)<42){E+=e;zc+=z*e;if(z<-1)L+=e;if(z>1)Rr+=e;}}if(k==0)E0=E;printf("  t%.0f E/E0 %.2f left %.2f right %.2f zc %.1f\n",t,E/E0,L/E0,Rr/E0,zc/E);}
 for(int j=0;j<=NZ+1;j++){a[0][j]=a[1][j];f[0][j]=f[1][j];}
 for(int i=1;i<=NR;i++){double r=(i-.5)*h,rp=(r+h/2)/r/h/h,rm=(r-h/2)/r/h/h;for(int j=1;j<=NZ;j++){double z=(j-NZ/2-.5)*h,q=a[i][j],hh=f[i][j]+c*q*q,pb=H*exp(-z*z/d/d)*os;
  double la=rp*(a[i+1][j]-q)-rm*(q-a[i-1][j])+(a[i][j+1]-2*q+a[i][j-1])/h/h,lf=rp*(f[i+1][j]-f[i][j])-rm*(f[i][j]-f[i-1][j])+(f[i][j+1]-2*f[i][j]+f[i][j-1])/h/h;
  double k2=s[i][j]*dt/2;
  b[i][j]=(b[i][j]*(1-k2)+dt*(la-q/sqrt(1+q*q)-2*c*M2*(hh+pb)*q))/(1+k2);w[i][j]=(w[i][j]*(1-k2)+dt*(lf-M2*hh))/(1+k2);}}
 for(int i=1;i<=NR;i++)for(int j=1;j<=NZ;j++){a[i][j]+=dt*b[i][j];f[i][j]+=dt*w[i][j];}
}}
