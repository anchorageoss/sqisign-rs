\\ The lattice behind the rule of TOY.txt (PARI/GP). Load it in gp with: \r lattice.gp
\\ then for example prof(191, 1006, 59, 10) or mc(20, 1000).
\\
\\ A chain with the two squares (a1, a2) and a response of degree q passes, after j steps,
\\ through a variety B_j, the quotient of E1^2 x E2^2 by the 2^j-torsion of the kernel.
\\ The maps E1 -> B_j with their degree form the lattice
\\   L_j = {(w, w') in Z[i]^2 : w = conj(a) w' modulo 2^j},  a = a1 + a2 i,
\\   Q(w, w') = (N(w) + q N(w')) / 2^j,
\\ of rank 4 over Z and determinant q^2. An automorphism of B_j that keeps the polarization
\\ gives an isometry of (L_j, Q).
\\
\\   prof(a1, a2, q, jmax)  for j = 0..jmax: the number of isometries and the minimum of Q
\\   mc(E, N)               N random q in [2^E/9, 2^E), q = 3 mod 4, 2^E - q prime: how often
\\                          the lattice at step E/2 - 2, E/2 - 1, E/2 has more than 8 isometries
gramj(a1, a2, q, j) = {
  my(M = 2^j, B, D, G, U);
  B = [a1 % M, (-a2) % M, 1, 0; a2 % M, a1 % M, 0, 1; M, 0, 0, 0; 0, M, 0, 0];
  D = matdiagonal([1, 1, q, q]);
  G = B * D * B~ / M;
  U = qflllgram(G);
  U~ * G * U
};
prof(a1, a2, q, jmax) = {
  my(G, o, mn);
  for (j = 0, jmax,
    G = gramj(a1, a2, q, j);
    /* for 4^j < q the group has at most 8 elements when j >= 2 (the vector (2^j, 0) spans
       the only shortest line), 64 at j = 0 and 32 at j = 1; the search is skipped there for
       the larger q, where it is slow, and 0 is printed */
    if (q > 20000 && 4^j < q, o = 0, o = qfauto(G)[1]);
    mn = qfminim(G, , 0)[2];
    print1(" ", j, ":", o, "/", mn));
  print("");
};
mc(E, N) = {
  my(lo = ceil(2^E/9), hi = 2^E, q, n, s, a1, a2, o, cnt = [0,0,0], small = 0, done = 0, types = Map(), h = E/2, t, key);
  while (done < N,
    q = lo + random(hi - lo);
    if (q % 4 != 3, next);
    n = hi - q;
    if (!isprime(n), next);
    s = qfbsolve(Qfb(1,0,1), n);
    a1 = abs(s[1]); a2 = abs(s[2]);
    if (a1 % 2 == 0, t = a1; a1 = a2; a2 = t);
    done++;
    if (4*q <= hi, small++);
    for (k = 1, 3,
      o = qfauto(gramj(a1, a2, q, h - 3 + k))[1];
      if (o > 8,
        cnt[k]++;
        key = [k, o];
        if (mapisdefined(types, key), mapput(types, key, mapget(types, key) + 1), mapput(types, key, 1)))));
  print("E=", E, " samples=", N, " with q<=2^E/4: ", small, " | special at E/2-2: ", cnt[1], " at E/2-1: ", cnt[2], " at E/2: ", cnt[3], " | [step index 1..3, order] counts: ", Mat(types));
};
