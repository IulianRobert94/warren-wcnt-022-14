D(x)=x*(3*x-1)*(3*x-2)/2;
{
foreach([5,8,11], cc, c0 = cc; read("conicfam_k.gp"); print("== target k = D(",(c0+1)/3,") = ", D((c0+1)/3));
  my(found=0);
  forstep(p=-1,-25,-1, if(found>=2, break); for(q=1,25, if(gcd(p,q)!=1, next); my(cd=conicdata(p,q)); if(cd[2]<=0 || issquare(cd[2]), next);
    my(R=iferr(scanconic(p,q),E,[[],[0],[]]));
    if(#R[3], my(h=R[3][1], T=orbpt(p,q,R[1],R[2],h[1],h[2],h[3]), P=T[1], rep=vector(3,i,[sign(P[i]),(abs(P[i])+1)/3]));
       print("p=",p," q=",q," Dd=",cd[2]," unit_digits=",#Str(R[2][1])," hits=",#R[3]," period=",h[4]," onS=",onS(P)," value=",sum(i=1,3,rep[i][1]*D(rep[i][2]))," digits=",#Str(vecmax(abs(P)))); found++; break))));
}
