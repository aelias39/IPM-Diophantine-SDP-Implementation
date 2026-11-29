needsPackage "SumsOfSquares";
print("M2_VERSION\t"|version#"VERSION");
R=QQ[x,y];
M=10^12;
f=(M*(x+y)^2-(x-y)^2)^2+((x+y)*(x-y))^2;
f=f/M^2;
print f;
z=transpose matrix {{x^2,x*y,y^2}};
sol=solveSOS(f,z,Solver=>"CSDP",TraceObj=>false,RoundTol=>20,Verbosity=>3);
print("STATUS\t"|toString status sol);
Q=sol#GramMatrix;
if Q===null then print "NO_GRAM" else (
    exactRing := ring Q === QQ;
    print("RATIONAL_GRAM\t"|toString exactRing);
    if exactRing then print("GRAM\t"|toString apply(flatten entries Q,toString));
    s := try sosPoly sol else null;
    if s===null then print "NO_SOS" else (
        good := coefficientRing(ring s)===QQ and value(s)==f and all(coefficients s,c->c>=0);
        print("M2_EXACT_SOS\t"|toString good);
    );
);
