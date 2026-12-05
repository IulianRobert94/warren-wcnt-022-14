/* Scan integral points of S: g(z1)+g(z2)+g(z3)=6, g(z)=z^3-z, organised by the planes
   z3 - 2 = (p/q)(z1+z2) through the rational line L3 = {z1+z2=0, z3=2}.
   With u1 = (z1+z2)/q, W = z1-z2, z3 = 2+p*u1 the residual conic is
       B u1^2 + 24 p^2 u1 + 3 q W^2 + 44 p - 4 q = 0,   B = q^3 + 4 p^3.
   For |p|<=PM, 1<=q<=QM, gcd(p,q)=1, |u1|<=UM we solve for W and print every
   nontrivial integral point (all |z_i|>=2, no z_i = -z_j) together with
   n0 = #{i: 3|z_i} and good = #{i: |z_i| = 2 mod 3}.
   Usage: conicscan PM QM UM */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long long ll; typedef __int128 i128;
static ll gcdl(ll a, ll b){ if(a<0)a=-a; if(b<0)b=-b; while(b){ ll t=a%b; a=b; b=t;} return a; }
static ll isqrt128(i128 n){ if(n<0) return -1; ll r=(ll)sqrtl((long double)n); while((i128)r*r>n) r--; while((i128)(r+1)*(r+1)<=n) r++; return r; }
static i128 g(i128 z){ return z*z*z-z; }
int main(int argc,char**argv){
  ll PM=atoll(argv[1]), QM=atoll(argv[2]), UM=atoll(argv[3]); ll c0=atoll(argv[4]); i128 K6=g(c0);
  long long tot=0, cnt[4][4]={{0}};
  for(ll p=-PM;p<=PM;p++){ if(p==0) continue;
   for(ll q=1;q<=QM;q++){ if(gcdl(p,q)!=1) continue;
    i128 B=(i128)q*q*q+(i128)4*p*p*p;
    if(B>=0) continue;               /* need indefinite conic */
    for(ll u1=-UM;u1<=UM;u1++){ if(u1==0) continue;
      i128 num = -(B*u1*u1 + (i128)12*c0*p*p*u1 + (i128)4*p*(3*c0*c0-1) - (i128)4*q);
      if(num<0) continue; if(num % (3*q)) continue;
      i128 W2 = num/(3*q); ll W=isqrt128(W2); if((i128)W*W!=W2) continue;
      for(int sg=-1; sg<=1; sg+=2){ ll Ws=sg*W; if(W==0 && sg==1) continue;
        ll u=q*u1; if(((u+Ws)%2+2)%2) continue;
        ll z1=(u+Ws)/2, z2=(u-Ws)/2, z3=c0+p*u1;
        if(llabs(z1)<2||llabs(z2)<2||llabs(z3)<2) continue;
        if(z1==-z2||z1==-z3||z2==-z3) continue;
        if(g(z1)+g(z2)+g(z3)!=K6){ fprintf(stderr,"CHECK FAIL %lld %lld %lld\n",z1,z2,z3); continue; }
        int n0=(z1%3==0)+(z2%3==0)+(z3%3==0);
        int good=(llabs(z1)%3==2)+(llabs(z2)%3==2)+(llabs(z3)%3==2);
        cnt[n0][good]++; tot++;
        printf("%lld %lld %lld  p=%lld q=%lld n0=%d good=%d\n",z1,z2,z3,p,q,n0,good);
      }
    }
   }
  }
  fprintf(stderr,"total %lld\n",tot);
  for(int a=0;a<4;a++){ fprintf(stderr,"n0=%d:",a); for(int b=0;b<4;b++) fprintf(stderr," good%d=%lld",b,cnt[a][b]); fprintf(stderr,"\n"); }
  return 0;
}
