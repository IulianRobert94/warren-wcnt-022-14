\\ Symbolic check of the conic-bundle parametrisation used in conicfam_k.gp (general c0):
\\ z1 = (q u1 + W)/2, z2 = (q u1 - W)/2, z3 = c0 + p u1 lie in the plane z3 - c0 = (p/q)(z1+z2), and
\\ g(z1)+g(z2)+g(z3) - g(c0) = (q u1/4) * Conic / q^3 ... we print the exact factorisation.
g(z) = z^3 - z;
z1 = (q*u1 + W)/2; z2 = (q*u1 - W)/2; z3 = c0 + p*u1;
B = q^3 + 4*p^3;
Conic = B*u1^2 + 12*c0*p^2*u1 + 3*q*W^2 + 4*p*(3*c0^2 - 1) - 4*q;
F = g(z1) + g(z2) + g(z3) - g(c0);
print("F - (u1/4)*Conic == 0 : ", F - (u1/4)*Conic == 0);
\\ Pell form: X = B u1 + 6 c0 p^2, Dd = -3 q B, Nn = 36 c0^2 p^4 - B(4p(3c0^2-1) - 4q)
X = B*u1 + 6*c0*p^2; Dd = -3*q*B; Nn = 36*c0^2*p^4 - B*(4*p*(3*c0^2-1) - 4*q);
print("X^2 - Dd W^2 - Nn == B*Conic : ", X^2 - Dd*W^2 - Nn == B*Conic);
