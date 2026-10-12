-- Reproduce the SAME polynomial family in Macaulay2. This script is supplied
-- for testing and has not been run unless explicitly recorded in results.
-- Choose a configured backend: "CSDP", "SDPA", "MOSEK", or "M2".
needsPackage "SumsOfSquares";
R = QQ[x,y];
backend = "CSDP";
scan({0,6,12,20}, k -> (
    M := 10^k;
    f := (M*x^2-y^2)^2 + (x*y)^2;
    print("exponent = " | toString k | ", backend = " | backend);
    print f;
    -- TraceObj=true matches the trace objective used by the Python Gram SDP.
    basis := transpose matrix {{x^2, x*y, y^2}};
    sol := try solveSOS(f, basis, Solver=>backend, TraceObj=>true) else null;
    if sol === null then print "solver raised an error"
    else (
        print status sol;
        s := try sosPoly sol else null;
        if s === null then print "no SOS decomposition returned"
        else (
            print s;
            print("coefficient ring = " | toString ring s);
            exactRing := coefficientRing(ring s) === QQ;
            print("QQ coefficients = " | toString exactRing);
            if exactRing then (
                print("exact identity check = " | toString(value(s) == f));
                print("nonnegative rational weights = " | toString all(coefficients s, c -> c >= 0));
            )
            else print "numerical decomposition only; no exact identity certified";
        );
    );
));
