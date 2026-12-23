# Reference values from the GAP package ALCO, for the tests of the Rust port.
#
# Run with GAP 4.14 or later and ALCO 1.1.2 or later installed:
#     gap -q alco_reference.g > alco_reference.json
#
# Every number is written exactly: a rational as the string "p/q" (or "n"), and an element
# a + b*sqrt(D) of a real quadratic field as {"D": D, "a": "p/q", "b": "p/q"}.
# Polynomials are lists of coefficients, constant term first.

LoadPackage("alco");;

# --- JSON output ---------------------------------------------------------------

SquareFreeOf := function(n)
    local result, p;
    result := 1;
    for p in Collected(Factors(n)) do
        if p[2] mod 2 = 1 then result := result * p[1]; fi;
    od;
    return result;
end;;

# The exact JSON form of a rational or real quadratic number.
Num := function(x)
    local N, k, s, a, b, r, D;
    if IsRat(x) then
        return Concatenation("\"", String(x), "\"");
    fi;
    if not (IsCyc(x) and ComplexConjugate(x) = x) then
        Error("not a real cyclotomic number: ", x);
    fi;
    N := Conductor(x);
    k := First(PrimeResidues(N), k -> GaloisCyc(x, k) <> x);
    s := GaloisCyc(x, k);
    a := (x + s) / 2;
    r := ((x - s) / 2)^2;
    if not (IsRat(a) and IsRat(r)) then
        Error("not in a quadratic field: ", x);
    fi;
    D := SquareFreeOf(NumeratorRat(r) * DenominatorRat(r));
    b := (x - s) / (2 * Sqrt(D));
    if not IsRat(b) or a + b * Sqrt(D) <> x then
        Error("could not write ", x, " as a + b*sqrt(D)");
    fi;
    return Concatenation("{\"D\": ", String(D), ", \"a\": \"", String(a),
        "\", \"b\": \"", String(b), "\"}");
end;;

# JSON for nested lists of numbers, for booleans and for integers.
Json := function(x)
    if x = true then return "true"; fi;
    if x = false then return "false"; fi;
    if x = fail then return "null"; fi;
    if IsString(x) and Length(x) > 0 then return Concatenation("\"", x, "\""); fi;
    if IsList(x) then
        return Concatenation("[", JoinStringsWithSeparator(List(x, Json), ", "), "]");
    fi;
    return Num(x);
end;;

# Print one object: a list of [key, value] pairs, where each value is already JSON text.
Object := function(pairs)
    return Concatenation("{", JoinStringsWithSeparator(
        List(pairs, p -> Concatenation("\"", p[1], "\": ", p[2])), ", "), "}");
end;;

entries := [];;
failures := [];;
current := "";;

# Evaluate f(D) and return its JSON, or record ALCO's error and return null.
BreakOnError := false;;
Try := function(name, f, D)
    local r;
    r := CALL_WITH_CATCH(f, [D]);
    if r[1] = true and Length(r) = 2 then return Json(r[2]); fi;
    Add(failures, Concatenation(name, " for ", current));
    return "null";
end;;
x := Indeterminate(Rationals, "x");;

# --- Jacobi polynomials ----------------------------------------------------------

for ab in [[0, 0], [1/2, 1/2], [-1/2, -1/2], [1/2, 3], [3, 1/2], [-1/2, 0], [5/2, 1/2]] do
    for k in [0 .. 5] do
        Add(entries, Object([["kind", "\"jacobi\""], ["k", String(k)],
            ["a", Num(ab[1])], ["b", Num(ab[2])],
            ["coefficients", Json(JacobiPolynomial(k, ab[1], ab[2]))]]));
    od;
od;

# --- Renormalized Jacobi polynomials Q_k^epsilon and R_k^epsilon ---------------------

for rd in [[2, 1], [2, 2], [2, 5], [3, 1], [3, 2], [3, 4], [3, 8], [4, 2], [5, 4], [24, 1]] do
    for eps in [0, 1] do
        for k in [0 .. 5] do
            Add(entries, Object([["kind", "\"renormalized_jacobi\""],
                ["rank", String(rd[1])], ["degree", String(rd[2])],
                ["epsilon", String(eps)], ["k", String(k)],
                ["Q", Json(CoefficientsOfUnivariatePolynomial(Q_k_epsilon(k, eps, rd[1], rd[2], x)))],
                ["R", Json(CoefficientsOfUnivariatePolynomial(R_k_epsilon(k, eps, rd[1], rd[2], x)))]]));
        od;
    od;
od;

# --- Designs -------------------------------------------------------------------------

# [rank, degree, angle set, cardinality]; cardinality "special" means the special bound.
# The first group is the list of examples in the ALCO manual.
r5 := Sqrt(5);; r17 := Sqrt(17);; r29 := Sqrt(29);; r53 := Sqrt(53);;
designs := [
    [2, 1, [0, 1/2], "special"], [2, 2, [0, 1/2], "special"], [2, 4, [0, 1/2], "special"],
    [2, 8, [0, 1/2], "special"], [3, 2, [1/4], "special"], [4, 2, [0, 1/3], "special"],
    [6, 2, [0, 1/4], "special"], [8, 2, [1/9], "special"], [5, 4, [0, 1/4], "special"],
    [3, 8, [0, 1/4, 1/2], "special"], [24, 1, [0, 1/16, 1/4], "special"],
    [2, 2, [0, (5 - r5)/10, (5 + r5)/10], "special"],
    [2, 23, [0, 1/4, 3/8, 1/2, 5/8, 3/4], "special"], [2, 5, [1/4, 5/8], "special"],
    [2, 6, [0, 1/3, 2/3], "special"], [2, 21, [3/8, 7/12], "special"],
    [2, 22, [0, 2/5, 3/5], "special"], [2, 7, [0, 1/4, 1/2, 3/4], "special"],
    [2, 22, [0, 1/3, 1/2, 2/3], "special"], [4, 4, [0, 1/4, 1/2], "special"],
    [3, 2, [0, 1/3], "special"], [5, 2, [0, 1/4], "special"], [9, 2, [0, 1/9], "special"],
    [28, 2, [0, 1/16], "special"], [4, 4, [0, 1/4], "special"], [4, 4, [1/9, 1/3], "special"],
    [16, 1, [0, 1/9], "special"], [4, 2, [0, 1/4, 1/2], "special"],
    [16, 1, [0, 1/16, 1/4], "special"],
    # Angle sets with two irrational angles in projective planes: 2m + 1 points, where m is the
    # dimension of the traceless part of the Jordan algebra.
    [3, 2, [(1 + (-1 + r17)/8)/3, (1 + (-1 - r17)/8)/3], 17],
    [3, 4, [(13 + r29)/42, (13 - r29)/42], 29],
    [3, 8, [(1 + (-1 + r53)/26)/3, (1 + (-1 - r53)/26)/3], 53],
    # The regular pentagon in the real projective line.
    [2, 1, [(5 + r5)/8, (5 - r5)/8], 5]
];;

for item in designs do
    PrintTo("*errout*", "design ", item{[1,2]}, "\n");
    current := Concatenation("rank ", String(item[1]), ", degree ", String(item[2]), ", angle set ", String(item[3]));
    D := JordanDesignByAngleSet(item[1], item[2], item[3]);
    if D = fail then Error("ALCO refused ", item); fi;
    pairs := [["kind", "\"design\""], ["rank", String(item[1])], ["degree", String(item[2])],
        ["angle_set", Json(JordanDesignAngleSet(D))],
        ["special_bound", Try("special bound", JordanDesignSpecialBound, D)],
        ["normalized_annihilator", Try("normalized annihilator", JordanDesignNormalizedAnnihilatorPolynomial, D)],
        ["normalized_indicator", Try("normalized indicator", JordanDesignNormalizedIndicatorCoefficients, D)],
        ["positive_indicator", Json(IsJordanDesignWithPositiveIndicatorCoefficients(D))]];
    if item[4] = "special" then v := JordanDesignSpecialBound(D); else v := item[4]; fi;
    if IsInt(v) and CALL_WITH_CATCH(JordanDesignAddCardinality, [D, v])[1] <> true then
        Add(failures, Concatenation("adding cardinality ", String(v), " for ", current));
        Add(pairs, ["cardinality", String(v)]);
    elif IsInt(v) then
        Append(pairs, [["cardinality", String(v)],
            ["annihilator", Try("annihilator", JordanDesignAnnihilatorPolynomial, D)],
            ["indicator", Try("indicator", JordanDesignIndicatorCoefficients, D)],
            ["strength", Try("strength", JordanDesignStrength, D)],
            ["regular_scheme", Json(IsRegularSchemeJordanDesign(D))],
            ["special_bound_design", Json(IsSpecialBoundJordanDesign(D))],
            ["association_scheme", Json(IsAssociationSchemeJordanDesign(D))],
            ["tight", Json(IsTightJordanDesign(D))]]);
        if IsRegularSchemeJordanDesign(D) then
            Add(pairs, ["subdegrees", Try("subdegrees", JordanDesignSubdegrees, D)]);
        fi;
        if IsAssociationSchemeJordanDesign(D) then
            s := Length(JordanDesignAngleSet(D));
            Append(pairs, [
                ["intersection_numbers", Try("intersection numbers", JordanDesignIntersectionNumbers, D)],
                ["reduced_adjacency_matrices", Try("reduced adjacency matrices", JordanDesignReducedAdjacencyMatrices, D)],
                ["first_eigenmatrix", Try("first eigenmatrix", JordanDesignFirstEigenmatrix, D)],
                ["second_eigenmatrix", Try("second eigenmatrix", JordanDesignSecondEigenmatrix, D)],
                ["multiplicities", Try("multiplicities", JordanDesignMultiplicities, D)],
                ["valencies", Try("valencies", DesignValencies, D)],
                ["krein_numbers", Try("Krein numbers", JordanDesignKreinNumbers, D)],
                ["q_polynomials", Json(List([0 .. s], k -> JordanDesignQPolynomials(D)(k)))],
                ["connection_coefficients", Json(JordanDesignConnectionCoefficients(D)(s))]]);
        fi;
    fi;
    Add(entries, Object(pairs));
od;

# --- Simple Euclidean Jordan algebras -------------------------------------------------

for rd in [[2, 1], [2, 3], [2, 5], [3, 1], [3, 2], [3, 4], [3, 8], [4, 1], [4, 2], [4, 4]] do
    PrintTo("*errout*", "algebra ", rd, "\n");
    J := SimpleEuclideanJordanAlgebra(rd[1], rd[2]);
    B := BasisVectors(Basis(J));
    n := Length(B);
    # Products of basis vectors b_i * b_j for i <= j, as sparse lists [k, coefficient].
    products := [];
    for i in [1 .. n] do
        for j in [i .. n] do
            c := Coefficients(Basis(J), B[i] * B[j]);
            Add(products, Concatenation("[", String(i - 1), ", ", String(j - 1), ", ",
                Json(Filtered(List([1 .. n], k -> [k - 1, c[k]]), p -> p[2] <> 0)), "]"));
        od;
    od;
    # A test element: sum of (k + 1) b_k, and its generic minimal polynomial and adjugate.
    y := Sum([1 .. n], k -> k * B[k]);
    Add(entries, Object([["kind", "\"jordan_algebra\""], ["rank", String(rd[1])],
        ["degree", String(rd[2])], ["dimension", String(n)],
        ["jordan_rank", String(JordanRank(J))], ["jordan_degree", String(JordanDegree(J))],
        ["basis_traces", Json(JordanBasisTraces(J))],
        ["gram_matrix", Json(JordanAlgebraGramMatrix(J))],
        ["products", Concatenation("[", JoinStringsWithSeparator(products, ", "), "]")],
        ["test_element_coefficients", Json([1 .. n])],
        ["test_element_minimal_polynomial", Json(GenericMinimalPolynomial(y))],
        ["test_element_adjugate", Json(Coefficients(Basis(J), JordanAdjugate(y)))]]));
od;

out := OutputTextUser();;
SetPrintFormattingStatus(out, false);;
WriteAll(out, Concatenation("{\"source\": \"ALCO ", GAPInfo.PackagesLoaded.alco[2], " on GAP ",
    GAPInfo.Version, "\",\n \"alco_errors\": ", Json(failures),
    ",\n \"entries\": [\n", JoinStringsWithSeparator(entries, ",\n"), "\n]}\n"));
QUIT;
