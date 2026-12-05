read("conicfam.gp");
{
forstep(p=-1,-30,-1, for(q=1,30, if(gcd(p,q)!=1, next); my(cd=conicdata(p,q)); if(cd[2]<=0 || issquare(cd[2]), next);
  my(R=scanconic(p,q)); if(#R[3], print("p=",p," q=",q," B=",cd[1]," Dd=",cd[2]," Nn=",cd[3]," #sols=",#R[1]," eps digits=",#Str(R[2][1])," hits=",#R[3]," first=",R[3][1]))));
}
