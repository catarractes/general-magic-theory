// a: light antisym field, U_p(a); phi: symmetric field mass M; V=U_p(a)+M^2/2 (phi+c a^2)^2 >=0
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define N 700
int main(int n_,char**v){double p=atof(v[1]),M=atof(v[2]),c=atof(v[3]),A=atof(v[4]),R=atof(v[5]),T=atof(v[6]);int swap=atoi(v[7]);
double dr=0.1,dt=0.03;static double a[N+1],b[N+1],u[N+1],w[N+1],s[N+1];
for(int i=0;i<=N;i++){double r=i*dr,g=A*exp(-r*r/R/R);if(swap){u[i]=r*g;a[i]=r*0.01*exp(-r*r/R/R);}else{a[i]=r*g;u[i]=-r*c*g*g/2;}double x=r-45;s[i]=x>0?0.0008*x*x:0;}
long n=T/dt;double sm=0,mx=0,amx=0;long cnt=0;
for(long k=0;k<=n;k++){
 double f0=u[1]/dr,a0=fabs(a[1]/dr);sm+=f0;cnt++;if(a0>amx)amx=a0;
 if(k%(n/8)==0){double E=0;for(int i=1;i<250;i++){double r=i*dr,g=a[i]/r,f=u[i]/r,ar=(a[i+1]-a[i-1])/2/dr-g,ur=(u[i+1]-u[i-1])/2/dr-f,h=f+c*g*g;
  E+=0.5*(b[i]*b[i]+w[i]*w[i]+ar*ar+ur*ur)+r*r*((pow(1+g*g,p)-1)/2/p+0.5*M*M*h*h);}
  printf("t %.3g E %.5g a_max %.3g phi_mean %.4g\n",k*dt,4*M_PI*E*dr,amx,sm/cnt);sm=0;cnt=0;amx=0;}
 for(int i=1;i<N;i++){double r=i*dr,g=a[i]/r,f=u[i]/r,q=1+g*g,h=f+c*g*g,F=sqrt(1/q);if(p!=0.5)F=pow(q,p-1);
  double fa=(a[i+1]-2*a[i]+a[i-1])/dr/dr-a[i]*F-2*c*M*M*h*a[i];
  double fu=(u[i+1]-2*u[i]+u[i-1])/dr/dr-r*M*M*h;
  b[i]=(b[i]*(1-s[i]*dt/2)+dt*fa)/(1+s[i]*dt/2);w[i]=(w[i]*(1-s[i]*dt/2)+dt*fu)/(1+s[i]*dt/2);}
 for(int i=1;i<N;i++){a[i]+=dt*b[i];u[i]+=dt*w[i];}
}}
