read("conicfam.gp");
p=-11;q=2; cd=conicdata(p,q); B=cd[1]; Dd=cd[2]; Nn=cd[3]; R=scanconic(p,q); S=R[1]; eps=R[2]; H=R[3];
print("B=",B," factor ",factor(B)," Dd=",Dd," factor ",factor(Dd), " Nn=",Nn," factor ",factor(Nn));
M=6*abs(B);
e2=[eps[1]^2+Dd*eps[2]^2, 2*eps[1]*eps[2]];
print("eps mod M: ", eps%M, "  eps^2 mod M: ", e2%M);
print("eps mod 2|B|: ", eps%(2*abs(B)), " eps mod 3: ",eps%3, " eps mod 9: ", eps%9);
\\ which (i,dir,k) are hits
for(i=1,#S, forstep(dir=-1,1,2, my(ks=[h[3]|h<-H, h[1]==i&&h[2]==dir]); if(#ks, print("i=",i," dir=",dir," S=",S[i]," #hits=",#ks," first ks=",ks[1..min(10,#ks)], " allodd? ", ks==vector(#ks,j,2*j-1)))));
