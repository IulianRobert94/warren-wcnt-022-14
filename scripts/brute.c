/* Brute-force search for 1 = (+/-)D(a) (+/-)D(b) (+/-)D(c), D(n) = n(3n-1)(3n-2)/2.
   Variables: z = +(3n-1) encodes +D(n), z = -(3n-1) encodes -D(n); then
   (+/-)D(n) = g(z)/6 with g(z) = z^3 - z, and the equation is g(z1)+g(z2)+g(z3) = 6.
   We list nontrivial solutions: all n_i >= 1, no cancelling pair (z_i = -z_j).
   Usage: brute NMAX   (searches n1, n2 <= NMAX; n3 is then forced). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long long ll;
typedef __int128 i128;
static i128 g(ll z){ i128 Z=z; return Z*Z*Z - Z; }
static ll D(ll n){ return n*(3*n-1)*(3*n-2)/2; }
int main(int argc,char**argv){
  ll N = atoll(argv[1]);
  ll cnt=0;
  /* z1 = s1*(3a-1), z2 = s2*(3b-1); by symmetry a<=b when s1==s2 */
  for(ll a=1;a<=N;a++) for(int s1=-1;s1<=1;s1+=2)
   for(ll b=1;b<=N;b++) for(int s2=-1;s2<=1;s2+=2){
     if(s1==s2 && b<a) continue;
     ll z1=s1*(3*a-1), z2=s2*(3*b-1);
     if(z1==-z2) continue;
     i128 r = (i128)6 - g(z1) - g(z2);
     /* find z3 with g(z3) = r */
     double dr=(double)r; double c=cbrt(dr); ll z3=llround(c);
     for(ll t=z3-2;t<=z3+2;t++){
       if(g(t)==r){
         ll m = t>0? t: -t;
         if(m%3!=2) continue;           /* must be +-(3n-1) with n>=1 */
         if(t==-z1 || t==-z2) continue;  /* cancelling pair */
         ll c3=(m+1)/3;
         /* canonical ordering to avoid duplicates: require |z3| >= |z2| when s3 equal etc: just print, dedupe later */
         printf("%lld %lld %lld  | %c%lld %c%lld %c%lld\n", z1,z2,t,
           s1>0?'+':'-',a, s2>0?'+':'-',b, t>0?'+':'-',c3);
         cnt++;
       }
     }
   }
  fprintf(stderr,"done N=%lld cnt=%lld\n",N,cnt);
  (void)D;
  return 0;
}
