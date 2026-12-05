read("conicfam.gp");
{
forstep(p=-1,-45,-1, for(q=1,45, if(gcd(p,q)!=1, next); my(cd=conicdata(p,q)); if(cd[2]<=0 || issquare(cd[2]), next);
  my(R=iferr(scanconic(p,q),E,print("ERR p=",p," q=",q," ",E); [[],[0],[]])); 
  if(#R[3], my(h=R[3][1], T=orbpt(p,q,R[1],R[2],h[1],h[2],h[3])); 
     print("p=",p," q=",q," B=",cd[1]," Dd=",cd[2]," Nn=",cd[3]," #classes=",#R[1]," unit_digits=",#Str(R[2][1])," hits=",#R[3]," period=",h[4]," first=",h," firstpt_digits=",#Str(vecmax(abs(T[1])))," onS=",onS(T[1])))));
}
