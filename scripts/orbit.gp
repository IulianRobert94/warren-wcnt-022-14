\\ Integral points on the conics C_v cut out on S: g(z1)+g(z2)+g(z3)=6 (g(z)=z^3-z)
\\ by the planes z3-2 = v (z1+z2) through the rational line L3 = {z1+z2=0, z3=2}.
\\ v = p/q, u = z1+z2 = q*u1, W = z1-z2, z3 = 2+p*u1.
\\ Conic: B u1^2 + 24 p^2 u1 + 3 q W^2 + 44 p - 4 q = 0, B = q^3 + 4 p^3.
\\ With X = B u1 + 12 p^2:  X^2 - Dd W^2 = Nn, Dd = -3 q B, Nn = 144 p^4 - B (44 p - 4 q).
g(z) = z^3 - z;
onS(P) = g(P[1]) + g(P[2]) + g(P[3]) == 6;

\\ from (p,q,X,W) back to (z1,z2,z3), or 0 if not integral
toZ(p,q,X,W) = {
  my(B = q^3 + 4*p^3, u1, u);
  if ((X - 12*p^2) % B, return(0));
  u1 = (X - 12*p^2) / B; u = q*u1;
  if ((u + W) % 2, return(0));
  [(u + W)/2, (u - W)/2, 2 + p*u1];
}

\\ orbit of a point P (z1+z2 != 0) under the unit group of Z[sqrt(Dd)], k = -K..K
orbitpts(P, K) = {
  my(u = P[1] + P[2], W = P[1] - P[2], v, p, q, B, Dd, X, eps, a, b, res = List(), Q, x, w, xn, wn, sgn);
  v = (P[3] - 2) / u; p = numerator(v); q = denominator(v);
  B = q^3 + 4*p^3; Dd = -3*q*B;
  if (Dd <= 0 || issquare(Dd), return([]));
  X = B * (u/q) + 12*p^2;
  if (X^2 - Dd*W^2 != 144*p^4 - B*(44*p - 4*q), error("conic check failed"));
  eps = quadunit(4*Dd);  \\ fundamental unit of Z[sqrt(Dd)] (disc 4Dd)
  \\ write eps = a + b*sqrt(Dd)
  a = real(eps); b = imag(eps);
  for (s1 = 0, 1,
    x = X; w = if (s1, -W, W);
    for (k = 1, K,
      xn = a*x + Dd*b*w; wn = b*x + a*w; x = xn; w = wn;
      Q = toZ(p, q, x, w); if (Q, listput(res, Q)));
    x = X; w = if (s1, -W, W);
    for (k = 1, K,
      xn = a*x - Dd*b*w; wn = -b*x + a*w; x = xn; w = wn;
      Q = toZ(p, q, x, w); if (Q, listput(res, Q))));
  Vec(res);
}
