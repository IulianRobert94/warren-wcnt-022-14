# 1 as ±D(a) ± D(b) ± D(c) with dodecahedral numbers in infinitely many ways (WCNT 022:14)

**Iulian Robert Andrei**, Independent researcher, Bucharest, Romania · 5 December 2026

Answer to problem 022:14 of the West Coast Number Theory problem list (Benjamin Warren; MathOverflow 416231): **yes**.

**Question (WCNT 2022 list, 022:14).** Can 1 be written as a sum and difference of at most three
dodecahedral numbers in infinitely many different ways? (Dodecahedral numbers:
D(x) = x(3x−1)(3x−2)/2 = C(3x,3), x ≥ 1: 1, 20, 84, 220, 455, …)

"Different ways" must exclude the trivial representations 1 = D(1) + D(a) − D(a).

## Theorem (NEW)

There are infinitely many triples of pairwise distinct positive integers (a, b, c) with

    D(a) + D(b) − D(c) = 1.

Explicitly, let

    eps = a0 + b0·√886,  a0 = 7743524593057655851637765,  b0 = 260148796464024194850378

(the fundamental unit of Z[√886], norm +1), eta = eps² = A + B·√886, and

    Y_0 + V_0·√886 = (44736700862 + 1502958859·√886)·eps,     Y_j + V_j·√886 = (Y_0 + V_0·√886)·eta^j.

Then for every j ≥ 0, m = (Y_j − 121)/1329 and n = (V_j + 1)/3 are positive integers and

    D(n − m) + D(11m + 1) − D(n + m) = 1,     with  n + m > n − m > 11m + 1 ≥ 12,

and m strictly increases with j. So the representations are infinitely many, pairwise different,
and nontrivial (three distinct positive indices; no cancelling pair). Changing all signs gives the
same for −1.

First member (j = 0):

    a = n−m = 7237475340275191785556375077580235
    b = 11m+1 = 5734563095122297894607617477515980
    c = n+m = 8280123175751973220939578255310413
    D(a) + D(b) − D(c) = 1.

Smallest nontrivial representation (exhaustive search, see below):
**1 = D(14211) − D(14199) − D(1937).** A second sporadic one: 1 = D(30729) − D(30727) − D(1783).

## Proof

1. **Identity.** With F(m,n) = 6n² − 4n − 1329m² − 242m − 13,

       D(n−m) + D(11m+1) − D(n+m) − 1 = −(9m/2)·F(m,n)

   (polynomial identity; by hand: D(n+m) − D(n−m) = m(27n² − 18n + 9m² + 2) and
   D(11m+1) − 1 = m(11979m² + 2178m + 121)/2). So F(m,n) = 0 implies the representation.

2. **Pell form.** With Y = 1329m + 121, V = 3n − 1:  Y² − 886V² + 3522 = −1329·F(m,n).
   Hence every integer solution of Y² − 886V² = −3522 with Y ≡ 121 (mod 1329) and V ≡ 2 (mod 3)
   gives integers m = (Y−121)/1329, n = (V+1)/3 with F(m,n) = 0.

3. **Norm.** a0² − 886b0² = 1, and 44736700862² − 886·1502958859² = −3522, so
   Y_j² − 886V_j² = −3522 for all j (multiplicativity of the norm).

4. **Congruences are preserved.** A = a0² + 886b0² = 1 + 1772·b0², B = 2a0b0, and 3 | b0.
   Since 1329 = 3·443, 1772 = 4·443, 886 = 2·443: A ≡ 1 (mod 1329), 886·B ≡ 0 (mod 1329),
   B ≡ 0 (mod 3). Therefore Y_{j+1} = A·Y_j + 886·B·V_j ≡ Y_j (mod 1329) and
   V_{j+1} = B·Y_j + A·V_j ≡ V_j (mod 3). Base case (direct computation): Y_0 ≡ 121 (mod 1329),
   V_0 ≡ 2 (mod 3).

5. **Sizes.** Y_0, V_0 > 0 and A, B > 0, so Y_j and V_j are positive and strictly increasing;
   m_0 ≈ 5.2·10^32 ≥ 1, so all m_j ≥ 1 and m_j is strictly increasing.
   From F = 0 and n > 0: 6n² > 1329m², so n > 14.8·m > 12m + 1, i.e. n − m > 11m + 1.
   So the indices n−m, 11m+1, n+m are distinct and ≥ 12, and D is strictly increasing on them. ∎

The identity, the norm, every congruence and the first 6 members (exact integers, the last with
285 digits) are checked in `scripts/family_verify.gp` (log `logs/family_verify.log`, "ALL CHECKS PASSED");
an independent pure-Python check of 8 members and of the two sporadic solutions is
`scripts/family_check.py` (log `logs/family_check.log`).

## Method

* Put z = ±(3x − 1). Then ±D(x) = g(z)/6 with g(z) = z³ − z, and the question becomes: integer
  points of the cubic surface S: g(z1) + g(z2) + g(z3) = 6 with |z_i| ≡ 2 (mod 3)
  (the sign of z_i is the sign in front of D). Without the congruence this is the tetrahedral
  problem of MO 405631 (Rouse's answer there uses a Pell equation as well; his family fails the
  congruence: it forces a − c = k ≡ 0 and b = 2k − 3 ≡ 1 mod 3 simultaneously, impossible).
* S contains exactly three rational lines, (t, −t, 2) and permutations; they carry the trivial
  representations D(1) + D(a) − D(a). The planes z3 − 2 = v(z1 + z2) through the line (t, −t, 2)
  cut S in that line plus a conic C_v (a conic bundle):
  (q³+4p³)u1² + 24p²u1 + 3qW² + 44p − 4q = 0, v = p/q, u = z1 + z2 = q·u1, W = z1 − z2.
  For p < 0 and 4|p|³ > q³ this is a Pell-type conic X² − 3q|B|W² = N.
* For each conic: all integral classes (PARI `bnfisintnorm`), orbits under the unit group,
  residues mod 6|B| (periodic) and signs at the four ends of the hyperbola; a class whose far
  points have z_i ≡ 2 (mod 3) exactly when z_i > 0 gives an infinite family (`conicfam.gp`).
  v = −11/2 gives the clean family above (there z1 = −(3(n+m)−1), z2 = 3(n−m)−1, z3 = 3(11m+1)−1).
* Observation used for the clean proof: if eps has norm 1 then eps² ≡ 1 + 2a0b0·√d (mod d);
  here this, plus 3 | b0, makes eta = eps² preserve every needed congruence.

## Searches (programs in `scripts/`, outputs in `logs/`)

| Search | Range | Result |
|---|---|---|
| `brute 14400` (all sign patterns, two indices ≤ 14400, third forced) | indices ≤ 14400 | only 1 = D(14211) − D(14199) − D(1937) |
| `tetra 40000` (surface S, no congruence) | two of the \|z_i\| ≤ 40000 | 76 nontrivial points, none dodecahedral |
| `conicscan 150 150 20000` (planes v = p/q) | \|p\|,q ≤ 150, \|u1\| ≤ 20000 | two dodecahedral points: the two sporadic ones above |
| `conicfam.gp` scan (`t_scan2.gp`) | −26 ≤ p ≤ −1, q ≤ 45 (p = −27 partial; stopped) | admissible Pell classes on 13 conics (log `scan2.log`), smallest first member 14 digits (v = −15/19) |

Remark (small-sample trap): among the first ~15 points of S with 3 ∤ z1z2z3 none was dodecahedral,
which looked like a 3-adic/real obstruction; larger searches show there is none.

## Literature status

* MO 416231 (Feb 2022): no answers (checked via the public StackExchange API, 2 and 5 Dec 2026). Later WCNT lists (2023, 2024) contain no update.
* MO 405631 (tetrahedral analogue): J. Rouse's Pell family; does not give dodecahedral solutions.
* arXiv 2608.08019 (Pollock's conjectures for icosahedral/dodecahedral numbers) concerns sums only.
* No source found with a dodecahedral family. Label: **NEW**.

## Numbers other than 1 (second part of 022:14)

### Theorem 2 (NEW, computer-assisted)

Let k = T(m) = m(m+1)(m+2)/6 be a tetrahedral number with 1 ≤ m ≤ 200 (k = 1, 4, 10, 20, 35, …, 1353400).
Then k and −k can each be written as ±D(a) ± D(b) ± D(d), with a, b, d pairwise distinct positive
integers, in infinitely many ways. This includes the dodecahedral numbers k = D(c) = T(3c−2) for
c ≤ 67 (1, 20, 84, 220, 455, 816, 1330, …, D(67) = 1333300) and also
tetrahedral numbers that are not dodecahedral (4, 10, 35, 56, …).
(Certificates: m ≤ 40 in `otherk.log` / `otherk_verify.log`, 41 ≤ m ≤ 100 in `otherk2.log` / `otherk_verify2.log`, 101 ≤ m ≤ 200 in `otherk3.log` / `otherk_verify3.log`; every m has one exactly verified member.)

Examples of explicit members (exact checks in `otherk_verify.log` and `otherk_verify2.log`;
re-checked independently in Python):

| k | representation |
|---|---|
| 4 = T(2) | 4 = D(7483) + D(29280) − D(29442) |
| 20 = D(2) | (221-digit member) |
| 56 = T(6) | 56 = D(22126) + D(86580) − D(87059) |
| 120 = T(8) | 120 = D(1712349) + D(4029505) − D(4130050) |
| 220 = D(4) | 220 = D(144155) − D(142110) − D(50092) |
| 680 = T(15) | 680 = D(6) + D(3) − D(4) |
| 2600 = T(24) | 2600 = D(124) + D(277) − D(285) |
| 7770 = T(35) | 7770 = D(839) − D(340) − D(820) |
| 9139 = D(13) | 9139 = D(1829) − D(750) − D(1786) |
| 17296 = T(46) | 17296 = D(82) − D(42) − D(78) |
| 62196 = T(71) | 62196 = D(26) + D(22) − D(24) |

**Proof (structure; the same for every m).** Put c0 = m + 1, so g(c0) = 6k, and the surface
g(z1)+g(z2)+g(z3) = 6k contains the line (t, −t, c0). For a plane z3 − c0 = (p/q)(z1+z2) put
u1 = (z1+z2)/q, W = z1 − z2, B = q³ + 4p³. Then (`conic_identity.gp`, symbolic in p, q, c0):

    g(z1)+g(z2)+g(z3) − g(c0) = (u1/4)·Conic,    X² − Dd·W² − Nn = B·Conic,
    Conic = B·u1² + 12c0p²u1 + 3qW² + 4p(3c0²−1) − 4q,  X = B·u1 + 6c0p²,
    Dd = −3qB,  Nn = 36c0²p⁴ − B(4p(3c0²−1) − 4q).

So every solution of the Pell-type equation X² − Dd·W² = Nn with X ≡ 6c0p² (mod |B|) and
q·u1 ≡ W (mod 2) is an integer point of the surface. For the (p, q) listed in `otherk.log`
(found by `otherk.gp`), `scanconic` computes all solution classes (`bnfisintnorm`), the
fundamental unit eps of Z[√Dd], and the orbit of each class modulo M = 6|B| (purely periodic,
period P). It reports a class S and residue k0 mod P such that the points S·eps^(±(k0 + jP)) are
integral and their coordinates z_i have, mod 3, exactly the residues for which |z_i| ≡ 2 (mod 3)
given the signs these points take as j → ∞. Those signs are the signs of the leading terms
α_i·C·eta^j (eta = eps^P, C ≠ 0), and α_1, α_2, α_3 are nonzero with α_i + α_j ≠ 0 (because √Dd is
irrational and |p| ≠ q), so for all large j the three |z_i| are distinct, ≥ 2, ≡ 2 (mod 3),
and tend to infinity. Writing z_i = ±(3x_i − 1) gives k = Σ ±D(x_i). One member per m is
verified exactly (`otherk_verify.gp`). ∎

The residue computation is a finite PARI computation (periods P ≤ 48354 for m ≤ 200), not checked by hand.
Label: **NEW** (computer-assisted). For k that is not ±(tetrahedral) the surface has no rational
line (the direction of a rational line is a rational point of the Fermat cubic x³+y³+z³ = 0, so by
Euler it is (1, −1, 0) up to order; then the line is (s, −s, c) with g(c) = 6k, c ∈ Z), so this
method does not apply; e.g. k = 2 is open here. Whether every tetrahedral k (all m) works is
UNVERIFIED (expected: the search found a certificate for every m tried, 1 ≤ m ≤ 200).

## Files

* `scripts/`: PARI/GP and C programs (`family_verify.gp`, `family_check.py`, `conic_identity.gp`, `conicfam.gp`,
  `otherk*.gp`, `brute.c`, `tetra.c`, `conicscan*.c`, …). Compile the C programs with `cc -O2 -o NAME NAME.c -lm`.
* `logs/`: their outputs, including `family_verify.log` ("ALL CHECKS PASSED") and the certificates for Theorem 2.

## Author

Iulian Robert Andrei. Claude (Anthropic) assisted with the search, the proof and the programs.
