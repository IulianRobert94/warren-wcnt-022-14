\\ For the plane v = p/q through L3 (z3 - 2 = v (z1+z2)) find all integral points of the
\\ residual conic C_v modulo the unit group of Z[sqrt(Dd)], follow each orbit, and report
\\ orbit positions k (mod period) at which the point is a NONTRIVIAL DODECAHEDRAL solution
\\ pattern: z_i = 2 mod 3 for z_i > 0 and z_i = 1 mod 3 for z_i < 0 (asymptotic signs).
\\ c0 = 3c-1 encodes the target k = D(c) (c0 = 2 <-> k = 1); set c0 before calling
if (type(c0) == "t_POL", c0 = 2);
g(z) = z^3 - z;
onS(P) = g(P[1]) + g(P[2]) + g(P[3]) == g(c0);
good(z) = (abs(z) % 3 == 2);

conicdata(p,q) = {
  my(B = q^3 + 4*p^3, Dd, Nn);
  Dd = -3*q*B; Nn = 36*c0^2*p^4 - B*(4*p*(3*c0^2-1) - 4*q);
  [B, Dd, Nn];
}
toZ(p,q,X,W) = {
  my(B = q^3 + 4*p^3, u1, u);
  if ((X - 6*c0*p^2) % B, return(0));
  u1 = (X - 6*c0*p^2) / B; u = q*u1;
  if ((u + W) % 2, return(0));
  [(u + W)/2, (u - W)/2, c0 + p*u1];
}
\\ fundamental unit of Z[sqrt(Dd)] with norm +1, as [a,b]
ordunit(Dd) = {
  my(e = quadunit(4*Dd), a = real(e), b = imag(e));
  if (a^2 - Dd*b^2 == -1, [a^2 + Dd*b^2, 2*a*b], [a, b]);
}
\\ all solutions of X^2 - Dd W^2 = Nn modulo the norm-1 units of Z[sqrt(Dd)]
normsols(Dd, Nn) = {
  my(d0 = core(Dd), f = sqrtint(Dd / d0), bnf, L, uK, res = List(), r, w, a, b, x, z, y = varhigher("y"));
  bnf = bnfinit(y^2 - d0, 1);
  L = bnfisintnorm(bnf, Nn);
  uK = lift(bnf.fu[1]);
  if (norm(Mod(uK, y^2 - d0)) == -1, uK = lift(Mod(uK, y^2 - d0)^2));
  \\ r = least r>0 with uK^r in Z[f sqrt d0] (coeff of y divisible by f, constant integral)
  w = Mod(1, y^2 - d0); r = 0;
  until (r > 0 && denominator(polcoef(lift(w), 0)) == 1 && denominator(polcoef(lift(w), 1)) == 1 && polcoef(lift(w), 1) % f == 0, w *= Mod(uK, y^2 - d0); r++);
  for (i = 1, #L,
    z = Mod(L[i], y^2 - d0);
    for (j = 0, r - 1,
      for (s = 0, 1,
        x = lift(z * Mod(uK, y^2 - d0)^j) * (-1)^s;
        a = polcoef(x, 0); b = polcoef(x, 1);
        if (denominator(a) == 1 && denominator(b) == 1 && b % f == 0,
          listput(res, [a, b / f])))));
  Vec(res);
}

\\ main: report orbit residue classes giving dodecahedral solutions at the far ends
\\ returns list of [solution index, dir, k mod period, period, residues, signs]
scanconic(p, q) = {
  my(cd = conicdata(p,q), B = cd[1], Dd = cd[2], Nn = cd[3], S, eps, M, out = List(),
     X, W, x, w, xn, wn, seen, P, k, c, sx, sw, sg, okk);
  if (p >= 0 || Dd <= 0 || issquare(Dd), return([]));
  S = normsols(Dd, Nn);
  eps = ordunit(Dd);
  M = 6 * abs(B);
  for (i = 1, #S,
    X = S[i][1]; W = S[i][2];
    if (X^2 - Dd*W^2 != Nn, error("normsol"));
    \\ exact sign of c = X + W sqrt(Dd) (note X^2 - Dd W^2 = Nn != 0)
    c = if (sign(X) == sign(W), sign(X), if (Nn > 0, sign(X), sign(W)));
    forstep (dir = -1, 1, 2,
      \\ signs of (X_k, W_k) at the end reached by eps^(dir*k), k -> +oo
      if (dir == 1, sx = c; sw = c, sx = sign(Nn)*c; sw = -sign(Nn)*c);
      \\ signs of z1, z2, z3 there
      if (abs(p) > q, sg = [sw, -sw, sx], sg = [-sx, -sx, sx]);
      x = X % M; w = W % M; seen = Map(); k = 0;
      while (!mapisdefined(seen, [x, w]),
        mapput(seen, [x, w], k);
        P = toZ(p, q, x, w);
        if (P,
          okk = 1;
          for (t = 1, 3, my(r = P[t] % 3); if (!((sg[t] > 0 && r == 2) || (sg[t] < 0 && r == 1)), okk = 0));
          if (okk, listput(out, [i, dir, k, 0, P % 3, sg])));
        if (dir == 1, xn = eps[1]*x + Dd*eps[2]*w; wn = eps[2]*x + eps[1]*w,
                      xn = eps[1]*x - Dd*eps[2]*w; wn = -eps[2]*x + eps[1]*w);
        x = xn % M; w = wn % M; k++);
      for (t = 1, #out, if (out[t][4] == 0 && out[t][1] == i && out[t][2] == dir, out[t][4] = k))));
  [S, eps, Vec(out)];
}
\\ explicit orbit point: solution S[i] times eps^(dir*k)
orbpt(p, q, S, eps, i, dir, k) = {
  my(cd = conicdata(p,q), Dd = cd[2], x = S[i][1], w = S[i][2], xn, wn);
  for (j = 1, k,
    if (dir == 1, xn = eps[1]*x + Dd*eps[2]*w; wn = eps[2]*x + eps[1]*w,
                  xn = eps[1]*x - Dd*eps[2]*w; wn = -eps[2]*x + eps[1]*w);
    x = xn; w = wn);
  [toZ(p, q, x, w), x, w];
}
