read("orbit.gp"); read("seeds6000.gp");
perms=[[1,2,3],[2,3,1],[3,1,2]];
canon(P)=vecsort(P);
S=Map(); todo=List();
addpt(P)={my(c=canon(P)); if(!mapisdefined(S,c), mapput(S,c,1); listput(todo,c));}
for(i=1,#seeds, addpt(seeds[i]));
nontriv(P)=vecmin(abs(P))>1 && P[1]!=-P[2] && P[1]!=-P[3] && P[2]!=-P[3];
{
for(round=1,2, my(cur=Vec(todo)); todo=List();
  for(i=1,#cur, if(vecmax(abs(cur[i]))>10^80, next);
    for(j=1,3, my(Q=vecextract(cur[i],perms[j]), L);
      if(Q[1]+Q[2]==0, next);
      L=orbitpts(Q,4);
      for(k=1,#L, if(nontriv(L[k]), addpt(L[k]))))));
}
M=Mat(S); pts=M[,1]~;
print("points: ",#pts, "  all on S: ", #select(P->!onS(P),pts)==0);
cnt=matrix(4,4);
{for(i=1,#pts, my(P=pts[i], n0=#select(x->x%3==0,P), good=#select(x->abs(x)%3==2,P)); cnt[n0+1,good+1]++);}
print("rows n0=0..3, cols good=0..3"); printp(cnt);
write("pts_round2.txt", pts);
