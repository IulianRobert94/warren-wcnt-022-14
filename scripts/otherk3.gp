\\ For k = T(m) = m(m+1)(m+2)/6 (tetrahedral; includes dodecahedral k = D(c), m = 3c-2),
\\ c0 = m+1 (g(c0) = 6k).  Find a plane v = p/q through the line (t,-t,c0) whose residual conic
\\ has an orbit class giving dodecahedral representations  k = (+-)D(a) (+-)D(b) (+-)D(d).
\\ Output one certificate line per m; plus an exact check of one explicit member.
D(x) = x*(3*x-1)*(3*x-2)/2;
T(m) = m*(m+1)*(m+2)/6;
cert(m, PMAX, QMAX) = {
  c0 = m + 1; read("conicfam_k.gp");
  forstep (p = -1, -PMAX, -1, for (q = 1, QMAX,
    if (gcd(p, q) != 1, next);
    my(cd = conicdata(p, q)); if (cd[2] <= 0 || issquare(cd[2]), next);
    my(R = iferr(scanconic(p, q), E, [[], [0], []]));
    if (#R[3],
      my(h = R[3][1], Tp, P, rep, val, okres, kk = h[3]);
      \\ explicit member in the hit class; if it is not yet asymptotic, go one period further
      for (tries = 0, 1,
        Tp = orbpt(p, q, R[1], R[2], h[1], h[2], kk); P = Tp[1];
        okres = (vecmin(apply(z -> abs(z) % 3 == 2, P)) == 1) && (#Set(abs(P)) == 3) && vecmin(abs(P)) >= 2;
        if (okres || h[4] > 3000, break); kk += h[4]);
      rep = vector(3, i, [sign(P[i]), (abs(P[i]) + 1)/3]);
      val = sum(i = 1, 3, rep[i][1] * D(rep[i][2]));
      return([m, T(m), p, q, cd[2], #Str(R[2][1]), h, okres, val == T(m), #Str(vecmax(abs(P)))]))));
  [m, T(m), "none found"];
}
{
for (m = 101, 200, my(r = cert(m, 30, 30)); print(r));
}
