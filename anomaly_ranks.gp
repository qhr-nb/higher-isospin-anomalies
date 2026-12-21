\\ Run with gp -fq anomaly_ranks.gp. The rank bounds and torsion are algebraic.
\\ The last two columns are numerical estimates at 40 decimal digits of precision.
default(parisizemax,512000000);
default(realprecision,40);
print("PARI/GP ",version());
print("q,conductor,torsion_size,lower,upper,numerical_order,derivative");
{
  for(q=2,12,
    D=q*(q^2-1);
    E=ellinit([0,-q*D^3]);
    P=[q*D,D^2];
    if(!ellisoncurve(E,P),error("Point check failed"));
    if(q==3,E=ellinit([0,-648]));
    b=ellrank(E);
    if(b[1]!=b[2],b=ellrank(E,3));
    a=ellanalyticrank(E);
    print(q,",",ellglobalred(E)[1],",",elltors(E)[1],",",b[1],",",b[2],",",a[1],",",a[2])
  )
}
T=ellinit([0,-648]);
G=ellheightmatrix(T,[[18,72],[9,9]])/2;
print("Triplet det(G) for hhat ~ h(x)/2: ",matdet(G));
print("Triplet count coefficient: ",Pi/(6*sqrt(matdet(G))));
quit
