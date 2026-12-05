/* All solutions of g(z1)+g(z2)+g(z3) = 6, g(z)=z^3-z, with |z1|,|z2| <= M,
   |z_i| >= 2, no pair z_i = -z_j (tetrahedral version, no congruence condition).
   Prints z1 z2 z3 (each unordered triple may appear several times; dedupe later). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long long ll; typedef __int128 i128;
static i128 g(ll z){ i128 Z=z; return Z*Z*Z-Z; }
int main(int argc,char**argv){
  ll M=atoll(argv[1]);
  for(ll z1=-M;z1<=M;z1++){ if(z1>=-1&&z1<=1) continue;
    for(ll z2=z1;z2<=M;z2++){ if(z2>=-1&&z2<=1) continue; if(z2==-z1) continue;
      i128 r=(i128)6-g(z1)-g(z2);
      ll c=llround(cbrt((double)r));
      for(ll t=c-2;t<=c+2;t++) if(g(t)==r){
        if(t>=-1&&t<=1) continue; if(t==-z1||t==-z2) continue;
        printf("%lld %lld %lld\n",z1,z2,t);
      }
    }
  }
  return 0;
}
