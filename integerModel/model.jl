# Integer Programming Model for the Lower Bound Problem (JuMP + Gurobi)
#
#   min q
#   s.t. sum_j x[i,j] = 1                 for all i in V
#        x[i,j] + x[l,j] <= 1             for all {i,l} in E, for all j   (independent set)
#        y[j] >= x[i,j]                   for all i, j
#        k >= sum_j y[j]
#        z >= sum_i d(i) * x[i,j]         for all j
#        q >= z,  q >= k
#        x, y binary;  k, z, q integer >= 0
#
# d(i) = degree of vertex i in the input graph.
#
# Input: DIMACS format (.col)
#   c ...                 comment (ignored)
#   p edge n m            n vertices, m edges ("p col n m" also accepted)
#   e u v                 edge between u and v, vertices numbered 1..n
#
# This file can be used in two ways:
#   1) from the command line, to solve one instance:
#        julia lower_bound.jl graph.col
#        julia lower_bound.jl graph.col --no-conflicts     (without the independent-set constraint)
#        julia lower_bound.jl graph.col --pure             (exactly the model above, no speed-ups)
#        julia lower_bound.jl graph.col --time-limit=600
#   2) with include("lower_bound.jl") from another script (e.g. run_tests.jl),
#      calling read_dimacs(...) and solve_lower_bound(...).
#
# Speed-ups (all on by default, all valid: they never change the optimal value):
#   reduce_bins : use only UB bins instead of |V|, where UB is the value of a greedy
#                 solution (the optimum has k <= q <= UB, so it never needs more bins).
#   lb_cut      : add q >= LB, with LB = max(max degree, ceil(sqrt(sum of degrees))).
#                 (k bins with load <= q and k <= q  =>  q^2 >= sum of degrees.)
#   warm_start  : give the greedy solution to Gurobi as a starting solution.
#
# Conflict constraint forms:
#   :edge          x[u,j] + x[v,j] <= 1 for every edge and bin (the one in the text; |E|*bins rows)
#   :neighborhood  sum_{l in N(i)} x[l,j] <= d(i) * (1 - x[i,j]) for every vertex and bin
#                  (same integer solutions, only |V|*bins rows; weaker LP, but much
#                  smaller for dense graphs)
#
# One-time setup in Julia:
#   using Pkg; Pkg.add(["JuMP", "Gurobi"])

using JuMP
using Gurobi

# ---------------------------------------------------------------------------
# One Gurobi environment for the whole session (the license is checked once)
# ---------------------------------------------------------------------------
const _GRB_ENV = Ref{Any}(nothing)

function gurobi_env()
    if _GRB_ENV[] === nothing
        _GRB_ENV[] = Gurobi.Env()
    end
    return _GRB_ENV[]
end

# ---------------------------------------------------------------------------
# Read a DIMACS graph file
# Returns (n, E, m_declared): E is a sorted list of edges (u, v) with u < v,
# without self-loops or duplicates.
# ---------------------------------------------------------------------------
function read_dimacs(path::AbstractString)
    n = 0
    m_declared = 0
    edges = Set{Tuple{Int,Int}}()
    for line in eachline(path)
        tokens = split(strip(line))
        isempty(tokens) && continue
        if tokens[1] == "p"
            n = parse(Int, tokens[3])
            m_declared = parse(Int, tokens[4])
        elseif tokens[1] == "e"
            u = parse(Int, tokens[2])
            v = parse(Int, tokens[3])
            u == v && continue
            push!(edges, (min(u, v), max(u, v)))
        end
    end
    n == 0 && error("No 'p edge n m' line found in $path")
    return n, sort(collect(edges)), m_declared
end

function adjacency(n::Int, E::Vector{Tuple{Int,Int}})
    adj = [Int[] for _ in 1:n]
    for (u, v) in E
        push!(adj[u], v)
        push!(adj[v], u)
    end
    return adj
end

# ---------------------------------------------------------------------------
# Bounds
# ---------------------------------------------------------------------------

# q >= max degree (a vertex's own load) and q^2 >= sum of degrees.
function trivial_lower_bound(d::Vector{Int})
    isempty(d) && return 0
    s = sum(d)
    r = isqrt(s)
    r * r < s && (r += 1)
    return max(1, maximum(d), r)
end

# Greedy: for q = start, start+1, ..., try to place the vertices (largest degree
# first) in q bins of capacity q, always in the least loaded allowed bin.
# Returns (value, bin_of) of the first feasible assignment, with bins relabeled 1..k.
function greedy_upper_bound(adj::Vector{Vector{Int}}, d::Vector{Int};
                            conflicts::Bool = true, start::Int = 1)
    n = length(adj)
    n == 0 && return 0, Int[]
    order = sortperm(d, rev = true)
    blocked = zeros(Int, n)          # blocked[b] == i  => bin b holds a neighbor of i

    for q in max(start, 1):n
        bin_of = zeros(Int, n)
        load = zeros(Int, q)
        fill!(blocked, 0)
        ok = true
        for i in order
            if conflicts
                for v in adj[i]
                    b = bin_of[v]
                    b > 0 && (blocked[b] = i)
                end
            end
            best = 0
            for b in 1:q
                load[b] + d[i] > q && continue
                conflicts && blocked[b] == i && continue
                if best == 0 || load[b] < load[best]
                    best = b
                end
            end
            if best == 0
                ok = false
                break
            end
            bin_of[i] = best
            load[best] += d[i]
        end

        if ok
            used = sort(unique(bin_of))
            relabel = Dict(b => t for (t, b) in enumerate(used))
            bins = [relabel[b] for b in bin_of]
            k = length(used)
            loads = zeros(Int, k)
            for i in 1:n
                loads[bins[i]] += d[i]
            end
            return max(k, maximum(loads)), bins
        end
    end
    # unreachable (q = n always works), kept as a safe fallback
    return max(n, maximum(d)), collect(1:n)
end

# Call f(); if it throws (e.g. attribute not available), return `default`.
function _safe(f, default)
    try
        return f()
    catch
        return default
    end
end

# ---------------------------------------------------------------------------
# Build and solve the model
# Returns a NamedTuple with the results (see the end of the function).
# ---------------------------------------------------------------------------
function solve_lower_bound(n::Int, E::Vector{Tuple{Int,Int}};
                           conflicts::Bool = true,
                           conflict_form::Symbol = :edge,
                           time_limit::Real = 3600.0,
                           threads::Int = 0,
                           reduce_bins::Bool = true,
                           lb_cut::Bool = true,
                           warm_start::Bool = true,
                           verbose::Bool = true)

    conflict_form in (:edge, :neighborhood) ||
        error("conflict_form must be :edge or :neighborhood")

    adj = adjacency(n, E)
    d = length.(adj)
    lb = trivial_lower_bound(d)
    ub, ub_bins = greedy_upper_bound(adj, d; conflicts = conflicts, start = lb)

    nb = reduce_bins ? ub : n
    V = 1:n
    B = 1:nb

    # ----------------------------- build -----------------------------------
    t0 = time()
    model = Model(() -> Gurobi.Optimizer(gurobi_env()))
    set_optimizer_attribute(model, "TimeLimit", Float64(time_limit))
    set_optimizer_attribute(model, "Threads", threads)
    verbose || set_silent(model)

    @variable(model, x[i in V, j in B], Bin)
    @variable(model, y[j in B], Bin)
    @variable(model, k >= 0, Int)
    @variable(model, z >= 0, Int)
    @variable(model, q >= 0, Int)

    @objective(model, Min, q)

    # each vertex in exactly one bin
    @constraint(model, [i in V], sum(x[i, j] for j in B) == 1)

    # vertices in the same bin form an independent set
    if conflicts
        if conflict_form == :edge
            @constraint(model, [e in E, j in B], x[e[1], j] + x[e[2], j] <= 1)
        else
            for i in V
                d[i] == 0 && continue
                @constraint(model, [j in B],
                            sum(x[l, j] for l in adj[i]) <= d[i] * (1 - x[i, j]))
            end
        end
    end

    # bin j is used if some vertex is in it
    @constraint(model, [i in V, j in B], y[j] >= x[i, j])

    # k counts the bins used
    @constraint(model, k >= sum(y[j] for j in B))

    # z is at least the load of every bin
    @constraint(model, [j in B], z >= sum(d[i] * x[i, j] for i in V))

    # q = max(z, k)
    @constraint(model, q >= z)
    @constraint(model, q >= k)

    # optional valid cut
    lb_cut && @constraint(model, q >= lb)

    # optional warm start with the greedy solution
    if warm_start
        k0 = maximum(ub_bins)
        loads = zeros(Int, k0)
        for i in V
            loads[ub_bins[i]] += d[i]
        end
        for i in V, j in B
            set_start_value(x[i, j], ub_bins[i] == j ? 1.0 : 0.0)
        end
        for j in B
            set_start_value(y[j], j <= k0 ? 1.0 : 0.0)
        end
        set_start_value(k, k0)
        set_start_value(z, maximum(loads))
        set_start_value(q, max(k0, maximum(loads)))
    end
    build_time = time() - t0

    # ----------------------------- solve -----------------------------------
    t1 = time()
    optimize!(model)
    wall_solve = time() - t1

    st = termination_status(model)
    has_sol = has_values(model)

    q_val = has_sol ? round(Int, value(q)) : missing
    k_val = has_sol ? round(Int, value(k)) : missing
    z_val = has_sol ? round(Int, value(z)) : missing
    bound = _safe(() -> objective_bound(model), missing)
    gap   = has_sol ? _safe(() -> relative_gap(model), missing) : missing
    nodes = _safe(() -> node_count(model), missing)
    stime = _safe(() -> solve_time(model), wall_solve)

    bins = Vector{Vector{Int}}()
    if has_sol
        for j in B
            members = [i for i in V if value(x[i, j]) > 0.5]
            isempty(members) || push!(bins, members)
        end
    end

    result = (
        status      = string(st),
        optimal     = st == MOI.OPTIMAL,
        timeout     = st == MOI.TIME_LIMIT,
        has_sol     = has_sol,
        q           = q_val,
        k           = k_val,
        z           = z_val,
        best_bound  = bound,
        gap         = gap,
        nodes       = nodes,
        lb_trivial  = lb,
        ub_greedy   = ub,
        n_bins      = nb,
        n_vars      = num_variables(model),
        n_cons      = _safe(() -> num_constraints(model; count_variable_in_set_constraints = false), missing),
        build_time  = build_time,
        solve_time  = stime,
        bins        = bins,
        degrees     = d,
    )

    if verbose
        println("\nStatus: ", result.status)
        if has_sol
            println("Lower bound (q):  ", q_val)
            println("Best bound:       ", bound)
            println("Bins used (k):    ", k_val)
            println("Largest load (z): ", z_val)
            println("\nBins:")
            for (t, members) in enumerate(bins)
                println("  bin $t  (load $(sum(d[i] for i in members))): ", members)
            end
        else
            println("No solution found.")
        end
    end

    return result
end

function solve_lower_bound(path::AbstractString; kwargs...)
    n, E, _ = read_dimacs(path)
    println("Graph: $n vertices, $(length(E)) edges")
    return solve_lower_bound(n, E; kwargs...)
end

# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    if isempty(ARGS) || startswith(ARGS[1], "--")
        println("Usage: julia lower_bound.jl <graph_file> [--no-conflicts] [--pure] [--time-limit=SECONDS]")
        exit(1)
    end
    tl = 3600.0
    for a in ARGS
        startswith(a, "--time-limit=") && (tl = parse(Float64, split(a, "=")[2]))
    end
    pure = "--pure" in ARGS
    solve_lower_bound(ARGS[1];
                      conflicts   = !("--no-conflicts" in ARGS),
                      time_limit  = tl,
                      reduce_bins = !pure,
                      lb_cut      = !pure,
                      warm_start  = !pure)
end