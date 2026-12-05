read("conicfam.gp");
D(n)=n*(3*n-1)*(3*n-2)/2;
dod(P)=vector(3,i,[sign(P[i]),(abs(P[i])+1)/3]);
check(P)= my(d=dod(P)); [onS(P), sum(i=1,3,d[i][1]*D(d[i][2])), vector(3,i,abs(P[i])%3)];
p=-11;q=2; R=scanconic(p,q); S=R[1]; eps=R[2]; H=R[3];
print("S=",S); print("eps=",eps, " norm=", eps[1]^2-conicdata(p,q)[2]*eps[2]^2);
print("#hits ",#H); for(j=1,6,print(H[j]));
for(j=1,3, my(h=H[j], T=orbpt(p,q,S,eps,h[1],h[2],h[3])); print("pt: ",T[1]," check ",check(T[1])); print("   dodeca: ",dod(T[1])));
