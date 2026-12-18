\\ Compute the rank of the (5,2) column on the fifth signed cubic.
\\ PARI/GP 2.19.1. Run with gp -q check_fifth_column_rank.gp.
{
  my(t0=-31/30, e=5989/180, f=325*x^4+840*x^3-489*x^2-1334*x+807);
  my(c=subst(f,x,x+t0), p=polcoef(c,1)/(2*e));
  my(q=(polcoef(c,2)-p^2)/(2*e), A=polcoef(c,3)-2*p*q, B=polcoef(c,4)-q^2);
  my(E=ellminimalmodel(ellinit([0,4*p^2-16*e*q,0,8*e*(4*p*A-8*e*B),(8*e*A)^2])));
  my(g=x^3+E.a4*x+E.a6, K=bnfinit(polredabs(g),1), r=ellrank(E));
  if(E[1..5] != [0,0,0,-2249367,1298468726], error("minimal model mismatch"));
  if(K.cyc != [18] || !bnfcertify(K), error("class group certification failed"));
  if(r[1..3] != [1,1,0], error("rank certificate mismatch"));
  if(!ellisoncurve(E,r[4][1]),error("invalid descent point"));
  print("minimal model = ", E[1..5]);
  print("certified descent field class group = ", K.cyc);
  print("rank interval and Cassels pairing correction = ", r[1..3]);
}
