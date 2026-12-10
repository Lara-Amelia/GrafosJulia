# Strengthened Integer Programming Model for a LOWER BOUND on the harmonious
# chromatic number h(G)  (JuMP + Gurobi, or HiGHS for testing without a license)
#
# This file does NOT change model.jl. It solves a tighter relaxation of harmonious
# coloring. Every condition below is necessary for a harmonious coloring with k colors,
# so the optimum (or the solver's best bound, if the time limit is hit) is a valid
# lower bound on h(G).
#
#   min k
#   s.t. sum_j x[i,j] = 1                          for all i in V
#        sum_{u in N[v]} x[u,j] <= y[j]            for all v in V, all j      (1) G^2 conflicts
#        sum_i d(i) x[i,j] <= k - 1                for all j                  (2) load <= k-1
#        k = sum_j y[j]
#        k >= max(Δ+1, ceil((1 + sqrt(1 + 8m)) / 2))                          (3) counting cut
#        symmetry breaking                                                    (4)
#        x, y binary;  k integer
#
# Why each condition is valid (h colors, harmonious):
#   (1) N[v] = v and its neighbors. Two neighbors of v with the same color would give
#       two edges with the same color pair, and v's color differs from its neighbors'.
#       So N[v] uses |N[v]| distinct colors: at most one vertex of N[v] per color.
#       (This is "each color class is an independent set in G^2"; it implies the proper
#       coloring constraint of model.jl, and y[j] >= x[i,j] since i is in N[i].)
#   (2) a color class has no internal edge, and its edges go to pairwise distinct other
#       colors, so the sum of degrees in a class is at most h - 1.
#       (model.jl uses load <= q, which allows one unit more.)
#   (3) N[v*] of a max-degree vertex needs Δ+1 colors; every edge needs its own pair of
#       colors, so h(h-1)/2 >= m.
#   (4) relabel colors: N[v*] gets colors 1..Δ+1 (fixed); the other vertices, in order of
#       decreasing degree, may only use colors 1..(Δ+1)+position; used colors are
#       1..k (y[j] >= y[j+1]). Any coloring can be relabeled to satisfy this.
#
# Number of bins: UB colors, UB = colors of a harmonious greedy (also the warm start).
#
# Usage:
#   julia modelStrong.jl graph.col [more.col | folder ...] [options]
#     --time-limit=SECONDS   (default 600)
#     --match=TEXT           only files whose name contains TEXT (e.g. simples_n100_)
#     --out=FILE.csv         append one row per instance (default: results_lower_bound_strong.csv
#                            next to this script)
#     --no-symmetry          disable (4)
#     --quiet
#   Solver: Gurobi by default; set LB_SOLVER=highs to use HiGHS instead.
#   One-time setup: using Pkg; Pkg.add(["JuMP", "Gurobi"])   (or "HiGHS")

using JuMP
using Dates

const SOLVER = lowercase(get(ENV, "LB_SOLVER", "gurobi"))
if SOLVER == "highs"
    using HiGHS
else
    using Gurobi
end

# one Gurobi environment for the whole session (license checked once)
const _GRB_ENV = Ref{Any}(nothing)

function make_model(time_limit::Real, threads::Int, verbose::Bool)
    if SOLVER == "highs"
        model = Model(HiGHS.Optimizer)
        set_optimizer_attribute(model, "time_limit", Float64(time_limit))
        threads > 0 && set_optimizer_attribute(model, "threads", threads)
    else
        _GRB_ENV[] === nothing && (_GRB_ENV[] = Gurobi.Env())
        model = Model(() -> Gurobi.Optimizer(_GRB_ENV[]))
        set_optimizer_attribute(model, "TimeLimit", Float64(time_limit))
        set_optimizer_attribute(model, "Threads", threads)
    end
    verbose || set_silent(model)
    return model
end

# ---------------------------------------------------------------------------
# Reading (same format and rules as model.jl: no self-loops, no duplicate edges)
# ---------------------------------------------------------------------------
function read_dimacs(path::AbstractString)
    n = 0
    edges = Set{Tuple{Int,Int}}()
    for line in eachline(path)
        tokens = split(strip(line))
        isempty(tokens) && continue
        if tokens[1] == "p"
            n = parse(Int, tokens[3])
        elseif tokens[1] == "e"
            u = parse(Int, tokens[2]); v = parse(Int, tokens[3])
            u == v && continue
            push!(edges, (min(u, v), max(u, v)))
        end
    end
    n == 0 && error("No 'p edge n m' line found in $path")
    return n, sort(collect(edges))
end

function adjacency(n::Int, E::Vector{Tuple{Int,Int}})
    adj = [Int[] for _ in 1:n]
    for (u, v) in E
        push!(adj[u], v); push!(adj[v], u)
    end
    return adj
end

# ---------------------------------------------------------------------------
# Bounds
# ---------------------------------------------------------------------------

# h >= Δ+1 and h(h-1)/2 >= m
function counting_lower_bound(n::Int, m::Int, Δ::Int)
    n == 0 && return 0
    k = max(1, Δ + 1)
    while k * (k - 1) < 2m
        k += 1
    end
    return k
end

# Harmonious greedy (first fit, decreasing degree). Returns colors 1..k.
function harmonious_greedy(adj::Vector{Vector{Int}}, order::Vector{Int})
    n = length(adj)
    color = zeros(Int, n)
    pairs = Set{Tuple{Int,Int}}()
    seen = zeros(Int, n + 1)
    for (stamp, v) in enumerate(order)
        for u in adj[v]
            color[u] != 0 && (seen[color[u]] = stamp)
            for w in adj[u]
                (w != v && color[w] != 0) && (seen[color[w]] = stamp)
            end
        end
        c = 1
        while true
            if seen[c] != stamp &&
               all(u -> color[u] == 0 || !((min(c, color[u]), max(c, color[u])) in pairs), adj[v])
                break
            end
            c += 1
        end
        color[v] = c
        for u in adj[v]
            color[u] != 0 && push!(pairs, (min(c, color[u]), max(c, color[u])))
        end
    end
    return color
end

# Relabel a coloring so it satisfies the symmetry breaking (4):
# clique vertices get 1..|C| (in clique order), the rest in order of first appearance.
function relabel(color::Vector{Int}, clique::Vector{Int}, rest::Vector{Int})
    map = Dict{Int,Int}()
    for v in clique
        map[color[v]] = length(map) + 1
    end
    for v in rest
        haskey(map, color[v]) || (map[color[v]] = length(map) + 1)
    end
    return [map[c] for c in color]
end

_safe(f, default) = try f() catch; default end

# ---------------------------------------------------------------------------
# Build and solve
# ---------------------------------------------------------------------------
function solve_strong(n::Int, E::Vector{Tuple{Int,Int}};
                      time_limit::Real = 600.0, threads::Int = 0,
                      symmetry::Bool = true, verbose::Bool = true)
    adj = adjacency(n, E)
    d = length.(adj)
    m = length(E)
    Δ = maximum(d)

    lb = counting_lower_bound(n, m, Δ)

    # order: N[v*] first (v* = max degree), then the rest by decreasing degree
    order_all = sortperm(d, rev = true)
    vstar = order_all[1]
    clique = vcat(vstar, sort(adj[vstar], by = u -> -d[u]))
    inclique = falses(n); inclique[clique] .= true
    rest = [v for v in order_all if !inclique[v]]
    order = vcat(clique, rest)

    greedy = harmonious_greedy(adj, order)
    ub = maximum(greedy)
    greedy = relabel(greedy, clique, rest)

    B = 1:ub
    # allowed bins per vertex (symmetry breaking)
    maxbin = zeros(Int, n)
    for (pos, v) in enumerate(order)
        maxbin[v] = symmetry ? min(pos, ub) : ub
    end

    t0 = time()
    model = make_model(time_limit, threads, verbose)

    @variable(model, x[i in 1:n, j in B; j <= maxbin[i]], Bin)
    @variable(model, y[j in B], Bin)
    @variable(model, lb <= k <= ub, Int)
    @objective(model, Min, k)

    @constraint(model, [i in 1:n], sum(x[i, j] for j in 1:maxbin[i]) == 1)

    # (1) closed neighborhoods are cliques in G^2
    for v in 1:n
        Nv = vcat(v, adj[v])
        for j in B
            terms = [x[u, j] for u in Nv if j <= maxbin[u]]
            isempty(terms) && continue
            @constraint(model, sum(terms) <= y[j])
        end
    end

    # (2) load of each color <= k - 1
    @constraint(model, [j in B],
                sum(d[i] * x[i, j] for i in 1:n if j <= maxbin[i]) <= k - 1)

    @constraint(model, k == sum(y))

    # (4) symmetry breaking
    if symmetry
        for (t, v) in enumerate(clique)
            fix(x[v, t], 1.0; force = true)
        end
        @constraint(model, [j in 1:ub-1], y[j] >= y[j+1])
    end

    # warm start with the (relabeled) greedy coloring
    if !symmetry || all(greedy[v] <= maxbin[v] for v in 1:n)
        for i in 1:n, j in 1:maxbin[i]
            is_fixed(x[i, j]) || set_start_value(x[i, j], greedy[i] == j ? 1.0 : 0.0)
        end
        for j in B
            set_start_value(y[j], j <= ub ? 1.0 : 0.0)
        end
        set_start_value(k, ub)
    end
    build_time = time() - t0

    t1 = time()
    optimize!(model)
    wall = time() - t1

    st = termination_status(model)
    has_sol = has_values(model)
    k_val = has_sol ? round(Int, value(k)) : missing
    bound = _safe(() -> objective_bound(model), missing)
    lb_proven = st == MOI.OPTIMAL ? k_val :
                (bound === missing ? lb : max(lb, ceil(Int, bound - 1e-6)))

    res = (status = string(st), optimal = st == MOI.OPTIMAL, k = k_val,
           best_bound = bound, lb_proven = lb_proven, lb_counting = lb,
           ub_greedy_harm = ub, n = n, m = m, max_degree = Δ,
           nodes = _safe(() -> node_count(model), missing),
           n_vars = num_variables(model), build_time = build_time,
           solve_time = _safe(() -> solve_time(model), wall))

    if verbose
        println("\nStatus: $(res.status)")
        println("Counting LB:        $lb")
        println("Proven LB (model):  $lb_proven")
        println("Model value k:      $k_val")
        println("Harmonious greedy:  $ub")
    end
    return res
end

# ---------------------------------------------------------------------------
# Command line: one CSV row appended per instance as soon as it finishes
# ---------------------------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    paths = filter(a -> !startswith(a, "--"), ARGS)
    isempty(paths) && (println("Usage: julia modelStrong.jl <graph.col | folder> ... [options]"); exit(1))
    opt(name, default) = something(
        (split(a, "=", limit = 2)[2] for a in ARGS if startswith(a, "--$name=")) |> x -> isempty(x) ? nothing : first(x),
        default)

    tl      = parse(Float64, opt("time-limit", "600"))
    match   = opt("match", "")
    out     = opt("out", joinpath(@__DIR__, "results_lower_bound_strong.csv"))
    sym     = !("--no-symmetry" in ARGS)
    verbose = !("--quiet" in ARGS)

    files = String[]
    for p in paths
        if isdir(p)
            for (dir, _, fs) in walkdir(p), f in fs
                endswith(f, ".col") && push!(files, joinpath(dir, f))
            end
        else
            push!(files, p)
        end
    end
    files = sort(filter(f -> occursin(match, basename(f)), files))

    header = "timestamp,instance,solver,symmetry,status,optimal,k,best_bound,lb_proven,lb_counting," *
             "ub_greedy_harm,n,m,max_degree,nodes,n_vars,build_time,solve_time,time_limit"
    isfile(out) || open(io -> println(io, header), out, "w")

    for f in files
        println("\n=== $(basename(f)) ===")
        n, E = read_dimacs(f)
        r = solve_strong(n, E; time_limit = tl, symmetry = sym, verbose = verbose)
        row = [Dates.format(now(), "yyyy-mm-dd HH:MM:SS"), basename(f), SOLVER, sym, r.status, r.optimal,
               r.k, r.best_bound, r.lb_proven, r.lb_counting, r.ub_greedy_harm, r.n, r.m, r.max_degree,
               r.nodes, r.n_vars, r.build_time, r.solve_time, tl]
        open(io -> println(io, join(row, ",")), out, "a")
        println("$(basename(f)): LB counting=$(r.lb_counting)  LB model=$(r.lb_proven)  " *
                "status=$(r.status)  UB greedy=$(r.ub_greedy_harm)")
    end
end
