needsPackage "SumsOfSquares";
print("M2_VERSION\t"|version#"VERSION");
R=QQ[x0,x1,x2,x3];
f=x0^4 + 200*x0^2*x1^2 + 20000*x0^2*x2^2 + 2000000*x0^2*x3^2 + 10000*x1^4 + 2000000*x1^2*x2^2 + 200000000*x1^2*x3^2 + 100000000*x2^4 + 20000000000*x2^2*x3^2 + 1000000000000*x3^4;
z=transpose matrix {{x0^2,x0*x1,x0*x2,x0*x3,x1^2,x1*x2,x1*x3,x2^2,x2*x3,x3^2}};
sol=solveSOS(f,z,Solver=>"CSDP",TraceObj=>true,RoundTol=>3,Verbosity=>1);
print("STATUS\t"|toString status sol);
Q=sol#GramMatrix;
if Q===null then print "NO_GRAM" else (
    print("RATIONAL_GRAM\t"|toString(ring Q===QQ));
    if ring Q===QQ then (
        scan(numRows Q,i->scan(numColumns Q,j->
            print("QENTRY "|toString i|" "|toString j|" "|toString Q_(i,j))));
    );
);
