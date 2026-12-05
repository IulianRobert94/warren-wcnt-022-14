\\ WCNT 022:14 -- infinite family of nontrivial representations
\\     1 = D(n-m) + D(11m+1) - D(n+m),   D(x) = x(3x-1)(3x-2)/2,
\\ for all (m,n) produced by the Pell-type recursion below.
\\ Run:  gp -q -s 400000000 family_verify.gp
D(x) = x*(3*x-1)*(3*x-2)/2;
ok = 1; chk(name, c) = print(if (c, "  OK   ", "  FAIL "), name); if (!c, ok = 0);

print("1. Polynomial identities (symbolic in m, n):");
F = 6*n^2 - 4*n - 1329*m^2 - 242*m - 13;            \\ the quadratic relation F(m,n) = 0
chk("D(n-m)+D(11m+1)-D(n+m)-1 == -(9/2) m F", D(n-m) + D(11*m+1) - D(n+m) - 1 == -(9/2)*m*F);
Y = 1329*m + 121; V = 3*n - 1;
chk("Y^2-886V^2+3522 == -1329 F   (Y=1329m+121, V=3n-1)", Y^2 - 886*V^2 + 3522 == -1329*F);

print("2. The unit of Z[sqrt(886)]:");
a = 7743524593057655851637765; b = 260148796464024194850378;
chk("a^2 - 886 b^2 == 1", a^2 - 886*b^2 == 1);
chk("quadunit(4*886) == a + b*w (fundamental unit)", quadunit(4*886) == a + b*quadgen(4*886));
chk("b == 0 mod 3", b % 3 == 0);
\\ eta = eps^2 = A + B sqrt(886)
A = a^2 + 886*b^2; B = 2*a*b;
chk("A^2 - 886 B^2 == 1", A^2 - 886*B^2 == 1);
chk("A == 1 mod 1329", A % 1329 == 1);
chk("886*B == 0 mod 1329", (886*B) % 1329 == 0);
chk("B == 0 mod 3", B % 3 == 0);
\\ hence (Y,V) -> (A Y + 886 B V, B Y + A V) preserves Y mod 1329 and V mod 3

print("3. The seed:");
s0 = [44736700862, 1502958859];
chk("s0 has norm -3522", s0[1]^2 - 886*s0[2]^2 == -3522);
Y0 = s0[1]*a + 886*s0[2]*b; V0 = s0[1]*b + s0[2]*a;    \\ (Y0 + V0 sqrt886) = s0 * eps
chk("Y0^2 - 886 V0^2 == -3522", Y0^2 - 886*V0^2 == -3522);
chk("Y0 == 121 mod 1329", Y0 % 1329 == 121);
chk("V0 == 2 mod 3", V0 % 3 == 2);
chk("Y0 > 121 and V0 > 0", Y0 > 121 && V0 > 0);

print("4. First members j = 0..5 (exact check of the dodecahedral identity):");
Yj = Y0; Vj = V0; mprev = 0;
{
for (j = 0, 5,
  my(m1 = (Yj - 121)/1329, n1 = (Vj + 1)/3, lhs);
  chk(Str("j=", j, ": m,n integral"), type(m1) == "t_INT" && type(n1) == "t_INT");
  chk(Str("j=", j, ": F(m,n)=0"), substvec(F, [m, n], [m1, n1]) == 0);
  lhs = D(n1 - m1) + D(11*m1 + 1) - D(n1 + m1);
  chk(Str("j=", j, ": D(n-m)+D(11m+1)-D(n+m) == 1"), lhs == 1);
  chk(Str("j=", j, ": n-m > 11m+1 >= 12, m increasing"), n1 - m1 > 11*m1 + 1 && 11*m1 + 1 >= 12 && m1 > mprev);
  if (j <= 1, print("     m = ", m1); print("     n = ", n1); print("     (a,b,c) = (n-m, 11m+1, n+m) = ", [n1 - m1, 11*m1 + 1, n1 + m1]));
  if (j > 1, print("     j=", j, ": m has ", #Str(m1), " digits"));
  mprev = m1;
  [Yj, Vj] = [A*Yj + 886*B*Vj, B*Yj + A*Vj]);
}
print(if (ok, "ALL CHECKS PASSED", "SOME CHECK FAILED"));
