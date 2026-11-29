needsPackage "SumsOfSquares";
print("M2_VERSION\t"|version#"VERSION");
R=QQ[x0,x1];
f=x0^4 + 2000000*x0^2*x1^2 + 1000000000000*x1^4;
z=transpose matrix {{x0^2,x0*x1,x1^2}};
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
