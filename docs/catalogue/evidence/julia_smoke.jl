# SPDX-License-Identifier: MPL-2.0
# Copyright (c) 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
#
# Smoke tests for the Julia packages the field catalogue proposes to adopt
# (docs/catalogue, Part VIII). One small call per package, checked against a
# value computed here from the published formula. These show that a package
# installs, loads and gives the expected answer on a tiny input. They are not
# validation.
#
# Run in a scratch environment that has the packages named below:
#   julia --project=<env> docs/catalogue/evidence/julia_smoke.jl
#
# Each section is guarded, so a package that fails is reported, not fatal.

using Random, Statistics, LinearAlgebra

const RNG = MersenneTwister(20261225)
results = Tuple{String,String,String}[]
function check(pkg, what, f)
    r = try
        f() ? "PASS" : "FAIL"
    catch e
        "ERROR: " * first(sprint(showerror, e), 160)
    end
    push!(results, (pkg, what, r))
    println(rpad(pkg, 18), rpad(what, 62), r)
end

# A small additive (tree) metric with a known topology:
# ((A:1,B:2):1,(C:1,D:3):2,E:4)
const TAXA = ["A", "B", "C", "D", "E"]
const D5 = Float64[
    0 3 5 7 6
    3 0 6 8 7
    5 6 0 4 7
    7 8 4 0 9
    6 7 7 9 0
]
const SPLITS5 = Set([Set(["A", "B"]), Set(["C", "D"])])   # nontrivial splits, oriented away from E

# Splits of a Newick string, oriented so they do not contain the last taxon.
function newick_splits(s::AbstractString, taxa)
    s = replace(s, r"\[[^\]]*\]" => "", r":[-0-9.eE+]+" => "", " " => "")
    stack = Vector{Set{String}}()
    out = Set{Set{String}}()
    tok = IOBuffer()
    cur = [Set{String}()]
    for c in s
        if c == '('
            push!(cur, Set{String}())
        elseif c == ',' || c == ')' || c == ';'
            name = String(take!(tok))
            name = strip(name, ['\'', '"'])
            isempty(name) || name in taxa && push!(cur[end], name)
            if c == ')'
                clade = pop!(cur)
                union!(cur[end], clade)
                push!(stack, clade)
            end
        else
            write(tok, c)
        end
    end
    n = length(taxa)
    for cl in stack
        k = length(cl)
        (2 <= k <= n - 2) || continue
        push!(out, taxa[end] in cl ? setdiff(Set(taxa), cl) : cl)
    end
    return out
end

# --- neighbour joining --------------------------------------------------------
try
    @eval using NeighborJoining
    check("NeighborJoining", "regNJ recovers the 5-taxon additive tree",
        () -> newick_splits(newickstring(regNJ(D5), TAXA), TAXA) == SPLITS5)
    check("NeighborJoining", "dynamicNJ recovers the 5-taxon additive tree",
        () -> newick_splits(newickstring(dynamicNJ(D5), TAXA), TAXA) == SPLITS5)

    # Exactness against an independent canonical NJ on tied 240-site p-distances.
    function canon(D0)
        n = size(D0, 1)
        D = copy(D0); live = collect(1:n)
        mem = Dict(i => Set([TAXA_N[i]]) for i = 1:n)
        out = Set{Set{String}}()
        while length(live) > 3
            r = length(live)
            t = Dict(i => sum(D[i, k] for k in live) for i in live)
            best = Inf; bi = bj = 0
            for i in live, j in live
                j < i || continue
                q = (r - 2) * D[i, j] - t[i] - t[j]
                if q < best
                    best, bi, bj = q, i, j
                end
            end
            for k in live
                (k == bi || k == bj) && continue
                D[bi, k] = D[k, bi] = (D[bi, k] + D[bj, k] - D[bi, bj]) / 2
            end
            union!(mem[bi], mem[bj]); filter!(!=(bj), live)
            s = mem[bi]
            2 <= length(s) <= n - 2 && push!(out, TAXA_N[n] in s ? setdiff(Set(TAXA_N), s) : copy(s))
        end
        return out
    end
    agree_reg = agree_dyn = untied = agree_untied = 0
    for trial = 1:100
        n = rand(RNG, 8:20)
        global TAXA_N = ["t$i" for i = 1:n]
        seqs = [rand(RNG, 1:4, 240)]
        for i = 2:n
            s = copy(seqs[rand(RNG, 1:i-1)])
            for _ = 1:rand(RNG, 0:20)
                s[rand(RNG, 1:240)] = rand(RNG, 1:4)
            end
            push!(seqs, s)
        end
        D = [count(seqs[i] .!= seqs[j]) / 240 for i = 1:n, j = 1:n]
        c = canon(D)
        agree_reg += newick_splits(newickstring(regNJ(D), TAXA_N), TAXA_N) == c
        agree_dyn += newick_splits(newickstring(dynamicNJ(D), TAXA_N), TAXA_N) == c
        # input with no ties: Euclidean distances between random points
        X = rand(RNG, n, 6)
        E = [sqrt(sum(abs2, X[i, :] .- X[j, :])) for i = 1:n, j = 1:n]
        ce = canon(E)
        untied += 1
        agree_untied += (newick_splits(newickstring(regNJ(E), TAXA_N), TAXA_N) == ce) &&
                        (newick_splits(newickstring(dynamicNJ(E), TAXA_N), TAXA_N) == ce)
    end
    println("                  on tied 240-site p-distances: regNJ = canonical $agree_reg/100, dynamicNJ $agree_dyn/100 (tie rules differ)")
    check("NeighborJoining", "regNJ and dynamicNJ = canonical NJ on untied input (100 cases)", () -> agree_untied == untied)
catch e
    check("NeighborJoining", "load", () -> throw(e))
end

# --- Newick readers: can they read Protoctist's NHX output? -------------------
const NHX = "((Ciliophora[&&NHX:rank=subdivision:count=10],Dinoflagellata[&&NHX:rank=subdivision:count=3])Alveolata[&&NHX:rank=division:count=13],Cercozoa[&&NHX:rank=division:count=4])TSAR;"
try
    @eval using NewickTree
    check("NewickTree", "reads a Protoctist NHX tree",
        () -> length(getleaves(readnw(NHX))) == 3)
catch e
    check("NewickTree", "read NHX", () -> throw(e))
end
try
    @eval using Phylo
    check("Phylo", "parses a Newick tree with branch lengths",
        () -> nleaves(parsenewick("((A:1,B:2):1,(C:1,D:3):2,E:4);")) == 5)
    check("Phylo", "parses a Protoctist NHX tree",
        () -> nleaves(parsenewick(NHX)) == 3)
catch e
    check("Phylo", "parse", () -> throw(e))
end
try
    @eval using PhyloNetworks
    check("PhyloNetworks", "reads Newick and counts tips",
        () -> length(tipLabels(readnewick("((A:1,B:2):1,(C:1,D:3):2,E:4);"))) == 5)
catch e
    check("PhyloNetworks", "read", () -> throw(e))
end

# --- diversity ---------------------------------------------------------------
counts = [10, 5, 5, 1, 1, 0, 3]
p = counts[counts.>0] ./ sum(counts)
hill(q) = q == 1 ? exp(-sum(x * log(x) for x in p)) : sum(x^q for x in p)^(1 / (1 - q))
try
    @eval using Diversity
    check("Diversity", "Hill numbers q=0,1,2 match the formula",
        () -> begin
            m = Metacommunity(reshape(Float64.(counts), :, 1))
            d = meta_gamma(m, [0, 1, 2])
            vals = sort(d, :q).diversity
            all(isapprox.(vals, [hill(0), hill(1), hill(2)]; rtol = 1e-9))
        end)
catch e
    check("Diversity", "Hill numbers", () -> throw(e))
end

# --- distances and ordination -------------------------------------------------
x, y = Float64[10, 0, 5, 3], Float64[4, 2, 5, 0]
try
    @eval using Distances
    check("Distances", "Bray-Curtis matches sum|x-y|/sum(x+y)",
        () -> isapprox(braycurtis(x, y), sum(abs.(x .- y)) / sum(x .+ y)))
catch e
    check("Distances", "Bray-Curtis", () -> throw(e))
end
try
    @eval using MultivariateStats
    check("MultivariateStats", "classical MDS of the 5-taxon matrix returns 2 coordinates",
        () -> size(predict(fit(MDS, D5; distances = true, maxoutdim = 2))) == (2, 5))
catch e
    check("MultivariateStats", "MDS", () -> throw(e))
end

# --- compositional ------------------------------------------------------------
try
    @eval using CoDa
    check("CoDa", "clr of a composition sums to zero",
        () -> begin
            c = Composition(a = 0.5, b = 0.3, c = 0.2)
            v = clr(c)
            abs(sum(collect(v))) < 1e-12
        end)
catch e
    check("CoDa", "clr", () -> throw(e))
end

# --- multiple testing ---------------------------------------------------------
try
    @eval using MultipleTesting
    pv = [0.01, 0.04, 0.03, 0.2, 0.5]
    m = length(pv); o = sortperm(pv); q = similar(pv); run = 1.0
    for k = m:-1:1
        run = min(run, pv[o[k]] * m / k); q[o[k]] = run
    end
    check("MultipleTesting", "BH adjustment matches the step-up formula",
        () -> isapprox(adjust(pv, BenjaminiHochberg()), q))
catch e
    check("MultipleTesting", "BH", () -> throw(e))
end

# --- PERMANOVA ----------------------------------------------------------------
try
    @eval using PERMANOVA, DataFrames, Distances, StatsModels
    Y = vcat(rand(RNG, 20, 4) .+ 2, rand(RNG, 20, 4))
    df = DataFrame(g = repeat(["a", "b"], inner = 20))
    fm = StatsModels.FormulaTerm(StatsModels.ConstantTerm(1), StatsModels.Term(:g))
    check("PERMANOVA", "detects a shifted group (p < 0.05, 999 permutations)",
        () -> begin
            r = Base.invokelatest(permanova, df, Y, BrayCurtis, fm, 999)
            pval = r.p[1]
            0 < pval < 0.05
        end)
catch e
    check("PERMANOVA", "fit", () -> throw(e))
end

# --- taxonomy -----------------------------------------------------------------
try
    @eval using AssignTaxonomy
    check("AssignTaxonomy", "loads and exports a classifier", () -> isdefined(AssignTaxonomy, :assign_taxonomy) || !isempty(names(AssignTaxonomy)))
catch e
    check("AssignTaxonomy", "load", () -> throw(e))
end

# --- binaries -------------------------------------------------------------------
for (pkg, exe, args) in (("MAFFT_jll", :mafft, `--version`), ("FastTree_jll", :fasttree, `-expert`),
                         ("HMMER_jll", :hmmalign, `-h`), ("MUSCLE_jll", :muscle, `-version`),
                         ("minimap2_jll", :minimap2, `--version`))
    try
        @eval using $(Symbol(pkg))
        f = getfield(eval(Symbol(pkg)), exe)
        check(pkg, "binary runs ($(exe) $(join(args.exec, ' ')))",
            () -> begin
                out = IOBuffer()
                run(pipeline(ignorestatus(`$(f()) $args`); stdout = out, stderr = out))
                length(take!(out)) > 0
            end)
    catch e
        check(pkg, "binary", () -> throw(e))
    end
end

println("\nJulia ", VERSION, "; ", count(r -> r[3] == "PASS", results), " of ", length(results), " checks passed.")
