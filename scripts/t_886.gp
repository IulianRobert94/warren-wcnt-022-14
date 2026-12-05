\\ Y^2 - 886 V^2 = -3522, Y = 1329 m + 121, V = 3 n - 1  ==>  D(n-m) + D(11m+1) - D(n+m) = 1
D(n)=n*(3*n-1)*(3*n-2)/2;
bnf=bnfinit(y^2-886,1);
print("class group: ",bnf.clgp, "  fu: ",bnf.fu, " norm(fu)=",norm(bnf.fu[1]));
e=quadunit(4*886); print("quadunit: ",e," norm ",norm(e));
L=bnfisintnorm(bnf,-3522); print("norm -3522 elements: ",L);
