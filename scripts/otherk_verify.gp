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
L = [[1,-11,2],[2,-4,3],[3,-4,3],[4,-3,4],[5,-7,3],[6,-4,3],[7,-4,3],[8,-5,3],[9,-10,9],[10,-3,4], [11,-8,3],[12,-6,7],[13,-4,3],[14,-4,5],[15,-4,3],[16,-3,4],[17,-4,3],[18,-10,9],[19,-3,4],[20,-4,3], [21,-5,3],[22,-9,13],[23,-8,3],[24,-5,3],[25,-7,6],[26,-4,3],[27,-10,3],[28,-5,3],[29,-11,9],[30,-4,3], [31,-3,4],[32,-7,3],[33,-4,3],[34,-3,4],[35,-5,3],[36,-8,3],[37,-5,3],[38,-11,9],[39,-10,1],[40,-3,4]];
{ for (i = 1, #L, print(checkm(L[i][1], L[i][2], L[i][3]))); }
