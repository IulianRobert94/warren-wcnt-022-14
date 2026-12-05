\\ Re-derive and check the certificates of otherk.log: for m = 1..MMAX, k = T(m):
\\ conic (p,q) from the log, all classes, unit, hit class (i,dir,k0,P); explicit member
\\ S_i * eps^(dir*(k0 + j*P)) for the first j in 0..3 that is a valid nontrivial representation.
D(x) = x*(3*x-1)*(3*x-2)/2;
T(m) = m*(m+1)*(m+2)/6;
mulZ(a, b, Dd) = [a[1]*b[1] + Dd*a[2]*b[2], a[1]*b[2] + a[2]*b[1]];
powZ(e, n, Dd) = { my(r = [1, 0]); while (n, if (n % 2, r = mulZ(r, e, Dd)); e = mulZ(e, e, Dd); n \= 2); r; }
checkm(m, p, q) = {
  c0 = m + 1; read("conicfam_k.gp");
  my(cd = conicdata(p, q), Dd = cd[2], R = scanconic(p, q), S = R[1], eps = R[2], H = R[3], h, e, Pt, z, rep, ok);
  if (!#H, return([m, "no hit"]));
  h = H[1];
  e = if (h[2] == 1, eps, [eps[1], -eps[2]]);
  for (j = 0, 3,
    Pt = mulZ(S[h[1]], powZ(e, h[3] + j*h[4], Dd), Dd);
    if (Pt[1]^2 - Dd*Pt[2]^2 != cd[3], error("norm"));
    z = toZ(p, q, Pt[1], Pt[2]);
    if (z == 0, error("integrality fails in hit class"));
    ok = onS(z) && vecmin(apply(t -> abs(t) % 3 == 2, z)) && #Set(abs(z)) == 3 && vecmin(abs(z)) >= 2;
    if (ok,
      rep = vector(3, i, [sign(z[i]), (abs(z[i]) + 1)/3]);
      return([m, T(m), p, q, Dd, h[1..4], j, sum(i = 1, 3, rep[i][1]*D(rep[i][2])) == T(m),
              if (#Str(vecmax(abs(z))) < 40, rep, Str(#Str(vecmax(abs(z))), " digits"))])));
  [m, "no valid member for j<=3"];
}
L = [[41,-5,3],[42,-5,3],[43,-13,9],[44,-4,3],[45,-4,3],[46,-7,3],[47,-10,9],[48,-4,3],[49,-11,2],[50,-4,5],[51,-3,4],[52,-4,3],[53,-4,5],[54,-3,4],[55,-3,4],[56,-7,3],[57,-10,3],[58,-4,3],[59,-4,5],[60,-7,3],[61,-4,3],[62,-5,3],[63,-3,4],[64,-5,3],[65,-4,3],[66,-10,9],[67,-5,3],[68,-4,3],[69,-4,3],[70,-4,3],[71,-7,6],[72,-4,3],[73,-4,3],[74,-5,3],[75,-6,7],[76,-3,4],[77,-7,11],[78,-7,3],[79,-3,4],[80,-7,11],[81,-4,3],[82,-4,3],[83,-4,3],[84,-4,3],[85,-9,10],[86,-4,3],[87,-3,4],[88,-13,6],[89,-5,3],[90,-3,4],[91,-10,3],[92,-5,3],[93,-5,3],[94,-5,3],[95,-7,3],[96,-7,6],[97,-6,7],[98,-4,3],[99,-5,3],[100,-4,3]];
{ for (i = 1, #L, print(checkm(L[i][1], L[i][2], L[i][3]))); }
