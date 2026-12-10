# Runs the integer model of model.jl (the regular lower-bound model, NOT modelStrong.jl)
# on the instances of the exact harmonious-coloring method (exactInstances/graphs/RAND*),
# and puts, on the same CSV row, the best result the exact method found for that graph,
# so both can be compared directly.
#
# One row is appended to the CSV AS SOON AS EACH INSTANCE FINISHES. Re-running skips
# instances already in the CSV, so an interrupted run continues where it stopped.
#
# Usage (from any folder):
#   julia runExactInstances.jl                      all sets RAND1..RAND4, one process
#   julia runExactInstances.jl RAND2                only one set  (-> resultsExact/results_RAND2.csv)
#   julia runExactInstances.jl RAND1 RAND3          several sets  (-> resultsExact/results_RAND1_RAND3.csv)
#   options:
#     --threads=N          Gurobi threads (default 0 = all cores; use less when running in parallel)
#     --time-limit=SEC     default 1800 (30 min)
#     --only-optimal       only instances the exact method solved to optimality
#     --out=FILE.csv       custom output file
#     --dry-run            list the instances and the exact results, solve nothing (no Gurobi needed)
#     --merge              join every resultsExact/results_*.csv into resultsExact/results_all.csv
#
# Instances are processed in this order: those the exact method solved to optimality
# first (smallest graphs first), then the others.
#
# To run the 4 sets in parallel, see runExactParallel.sh.

using Dates

# ===========================================================================
# CONFIGURATION
# ===========================================================================
const ROOT          = @__DIR__
const GRAPHS_DIR    = joinpath(ROOT, "exactInstances", "graphs")
const EXACT_DIRS    = [joinpath(ROOT, "exactResults", "out")]   # folders with the exact method's <ORDERING>_<set>.txt
const OUT_DIR       = joinpath(ROOT, "resultsExact")
const ALL_SETS      = ["RAND1", "RAND2", "RAND3", "RAND4"]

# model.jl settings (same defaults as testsModel.jl)
const CONFLICTS     = true
const CONFLICT_FORM = :edge
const REDUCE_BINS   = true
const LB_CUT        = true
const WARM_START    = true

# ===========================================================================
# Exact method results
# ===========================================================================

# One line: instance/MyTests/RAND1/30_0.05.txt;8.0;8.0;0.0;73207;99.35;0
# memory-limit lines: ...;-;-;-;-;memlimit;-
struct ExactRun
    ordering::String
    sol::Union{Float64,Missing}
    bound::Union{Float64,Missing}
    gap::Union{Float64,Missing}
    nodes::Union{Int,Missing}
    time::Union{Float64,Missing}     # missing on timeout / memlimit
    status::String                   # "optimal", "timeout", "memlimit", "other"
end

_num(s) = (x = tryparse(Float64, strip(s)); x === nothing ? missing : x)

# key: "RAND1/30_0.05.txt"
function read_exact_results()
    runs = Dict{String,Vector{ExactRun}}()
    for dir in EXACT_DIRS
        isdir(dir) || continue
        for f in sort(readdir(dir))
            endswith(f, ".txt") || continue
            m = match(r"^(.*)_(\d+)\.txt$", f)
            m === nothing && continue
            ordering = m.captures[1]
            for line in eachline(joinpath(dir, f))
                parts = split(strip(line), ';')
                length(parts) < 7 && continue
                path = split(parts[1], '/')
                length(path) < 2 && continue
                key = path[end-1] * "/" * path[end]
                sol, bound, gap = _num(parts[2]), _num(parts[3]), _num(parts[4])
                nodes = tryparse(Int, strip(parts[5]))
                t = strip(parts[6])
                time = _num(t)
                status = t == "memlimit" ? "memlimit" :
                         t == "timeout"  ? "timeout"  :
                         (sol !== missing && bound !== missing && sol <= ceil(bound - 1e-6)) ? "optimal" : "other"
                push!(get!(runs, key, ExactRun[]),
                      ExactRun(ordering, sol, bound, gap, nodes === nothing ? missing : nodes, time, status))
            end
        end
    end
    return runs
end

# Best over all runs (orderings) of one instance
function summarize_exact(rs::Vector{ExactRun})
    sols   = [r.sol for r in rs if r.sol !== missing]
    bounds = [r.bound for r in rs if r.bound !== missing]
    opt    = [r for r in rs if r.status == "optimal"]
    best_sol   = isempty(sols) ? missing : Int(round(minimum(sols)))
    best_bound = isempty(bounds) ? missing : ceil(Int, maximum(bounds) - 1e-6)
    # optimal if some run proved it, or the best solution meets the best bound of all runs
    optimal = !isempty(opt) || (best_sol !== missing && best_bound !== missing && best_sol <= best_bound)
    opt_times = [r.time for r in opt if r.time !== missing]
    return (exact_best_sol   = best_sol,
            exact_best_bound = best_bound,
            exact_optimal    = optimal,
            exact_n_runs     = length(rs),
            exact_n_optimal  = length(opt),
            exact_n_timeout  = count(r -> r.status == "timeout", rs),
            exact_n_memlimit = count(r -> r.status == "memlimit", rs),
            exact_best_time  = isempty(opt_times) ? missing : minimum(opt_times),
            exact_orderings_optimal = join([r.ordering for r in opt], "|"))
end

# ===========================================================================
# Instances
# ===========================================================================

# "30_0.05.txt" -> (30, 0.05)
function name_params(file)
    m = match(r"^(\d+)_([\d.]+)\.txt$", file)
    m === nothing && return (missing, missing)
    return parse(Int, m.captures[1]), parse(Float64, m.captures[2])
end

function list_instances(sets, exact, only_optimal::Bool)
    inst = []
    for s in sets
        dir = joinpath(GRAPHS_DIR, s)
        isdir(dir) || error("Folder not found: $dir")
        for f in readdir(dir)
            endswith(f, ".txt") || continue
            key = "$s/$f"
            ex = haskey(exact, key) ? summarize_exact(exact[key]) : nothing
            only_optimal && (ex === nothing || !ex.exact_optimal) && continue
            n, p = name_params(f)
            push!(inst, (set = s, file = f, key = key, path = joinpath(dir, f), n = n, p = p, exact = ex))
        end
    end
    # exact-optimal first, then by size, density, set
    sort!(inst, by = x -> (x.exact === nothing || !x.exact.exact_optimal,
                           coalesce(x.n, 0), coalesce(x.p, 0.0), x.set))
    return inst
end

# ===========================================================================
# CSV (plain text, one row appended and flushed per instance)
# ===========================================================================
const COLUMNS = [
    # instance
    :timestamp, :set, :instance, :n_name, :p_name, :vertices, :edges, :max_degree,
    # the comparison, side by side
    :model_lb, :exact_best_sol, :exact_best_bound, :diff_exact_minus_model, :ratio_model_over_exact,
    :model_equals_exact, :model_optimal, :exact_optimal, :lb_counting,
    # model details
    :model_status, :model_q, :model_k, :model_z, :model_best_bound, :model_gap,
    :model_lb_trivial, :model_ub_greedy, :model_n_bins, :model_nodes, :model_n_vars, :model_n_cons,
    :model_build_time, :model_solve_time, :model_total_time,
    # exact method details
    :exact_n_runs, :exact_n_optimal, :exact_n_timeout, :exact_n_memlimit, :exact_best_time,
    :exact_orderings_optimal,
    # settings
    :time_limit, :threads, :error,
]

_cell(x) = x === missing || x === nothing ? "" :
           x isa AbstractFloat ? string(round(x, digits = 6)) :
           (s = string(x); occursin(r"[,\"\n]", s) ? "\"" * replace(s, "\"" => "\"\"") * "\"" : s)

function append_row(path, row::Dict{Symbol,Any})
    new = !isfile(path)
    open(path, "a") do io
        new && println(io, join(string.(COLUMNS), ","))
        println(io, join([_cell(get(row, c, missing)) for c in COLUMNS], ","))
        flush(io)
    end
end

function done_instances(path)
    done = Set{String}()
    isfile(path) || return done
    lines = readlines(path)
    isempty(lines) && return done
    header = split(lines[1], ",")
    is = findfirst(==("set"), header); ii = findfirst(==("instance"), header)
    (is === nothing || ii === nothing) && return done
    for l in lines[2:end]
        p = split(l, ",")
        length(p) >= max(is, ii) && push!(done, "$(p[is])/$(p[ii])")
    end
    return done
end

# h >= Δ+1 and h(h-1)/2 >= m  (for reference: closed-form lower bound)
function counting_lb(m, Δ)
    k = Δ + 1
    while k * (k - 1) < 2m
        k += 1
    end
    return k
end

# ===========================================================================
# Run
# ===========================================================================
function run_instance(x, time_limit, threads)
    n, E, _ = read_dimacs(x.path)
    d = zeros(Int, n)
    for (u, v) in E
        d[u] += 1; d[v] += 1
    end
    Δ = n == 0 ? 0 : maximum(d)
    row = Dict{Symbol,Any}(
        :timestamp => Dates.format(now(), "yyyy-mm-dd HH:MM:SS"),
        :set => x.set, :instance => x.file, :n_name => x.n, :p_name => x.p,
        :vertices => n, :edges => length(E), :max_degree => Δ, :lb_counting => counting_lb(length(E), Δ),
        :time_limit => time_limit, :threads => threads)

    if x.exact !== nothing
        for (k, v) in pairs(x.exact)
            row[k] = v
        end
    end

    t0 = time()
    try
        r = solve_lower_bound(n, E; conflicts = CONFLICTS, conflict_form = CONFLICT_FORM,
                              time_limit = time_limit, threads = threads,
                              reduce_bins = REDUCE_BINS, lb_cut = LB_CUT, warm_start = WARM_START,
                              verbose = false)
        # proven lower bound of the model: q if optimal, otherwise the best bound
        model_lb = r.optimal ? r.q :
                   (r.best_bound === missing ? r.lb_trivial : max(r.lb_trivial, ceil(Int, r.best_bound - 1e-6)))
        merge!(row, Dict{Symbol,Any}(
            :model_status => r.status, :model_q => r.q, :model_k => r.k, :model_z => r.z,
            :model_best_bound => r.best_bound, :model_gap => r.gap, :model_lb_trivial => r.lb_trivial,
            :model_ub_greedy => r.ub_greedy, :model_n_bins => r.n_bins, :model_nodes => r.nodes,
            :model_n_vars => r.n_vars, :model_n_cons => r.n_cons, :model_build_time => r.build_time,
            :model_solve_time => r.solve_time, :model_optimal => r.optimal, :model_lb => model_lb))
        ex = get(row, :exact_best_sol, missing)
        if ex !== missing
            row[:diff_exact_minus_model] = ex - model_lb
            row[:ratio_model_over_exact] = model_lb / ex
            row[:model_equals_exact]     = model_lb == ex
        end
    catch e
        row[:error] = sprint(showerror, e)
        row[:model_status] = "ERROR"
    end
    row[:model_total_time] = time() - t0
    return row
end

function merge_csvs()
    files = sort(filter(f -> startswith(f, "results_") && endswith(f, ".csv") && f != "results_all.csv",
                        readdir(OUT_DIR)))
    isempty(files) && (println("Nothing to merge in $OUT_DIR"); return)
    out = joinpath(OUT_DIR, "results_all.csv")
    open(out, "w") do io
        header_written = false
        for f in files
            lines = readlines(joinpath(OUT_DIR, f))
            isempty(lines) && continue
            header_written || (println(io, lines[1]); header_written = true)
            foreach(l -> println(io, l), lines[2:end])
        end
    end
    println("Merged $(length(files)) files into $out")
end

function main(args)
    opt(name, default) = (a = findfirst(s -> startswith(s, "--$name="), args);
                          a === nothing ? default : split(args[a], "=", limit = 2)[2])
    if "--merge" in args
        merge_csvs(); return
    end
    sets = [s for s in args if !startswith(s, "--")]
    isempty(sets) && (sets = ALL_SETS)
    threads      = parse(Int, opt("threads", "0"))
    time_limit   = parse(Float64, opt("time-limit", "1800"))
    only_optimal = "--only-optimal" in args
    dry_run      = "--dry-run" in args
    mkpath(OUT_DIR)
    out = opt("out", joinpath(OUT_DIR, "results_" * join(sets, "_") * ".csv"))

    exact = read_exact_results()
    instances = list_instances(sets, exact, only_optimal)
    done = done_instances(out)
    todo = filter(x -> !(x.key in done), instances)

    n_opt = count(x -> x.exact !== nothing && x.exact.exact_optimal, instances)
    println("Sets: $(join(sets, ", "))  |  instances: $(length(instances)) " *
            "($n_opt solved to optimality by the exact method)  |  already in CSV: $(length(instances) - length(todo))")
    println("Output: $out  |  time limit: $(time_limit)s  |  threads: $threads")

    if dry_run
        for x in instances
            e = x.exact
            println(rpad(x.key, 22),
                    e === nothing ? "no exact result" :
                    "exact best=$(e.exact_best_sol) bound=$(e.exact_best_bound) optimal=$(e.exact_optimal) " *
                    "runs=$(e.exact_n_runs) (opt $(e.exact_n_optimal), timeout $(e.exact_n_timeout))")
        end
        return
    end

    # warm-up: compile on a tiny instance, not recorded
    if !isempty(todo)
        small = argmin(x -> coalesce(x.n, typemax(Int)), instances)
        n, E, _ = read_dimacs(small.path)
        solve_lower_bound(n, E; time_limit = 10.0, threads = threads, verbose = false)
    end

    for (i, x) in enumerate(todo)
        print("[$i/$(length(todo))] $(x.key) ... ")
        row = run_instance(x, time_limit, threads)
        append_row(out, row)
        println("model LB=$(get(row, :model_lb, "-")) ($(get(row, :model_status, "-"))), " *
                "exact best=$(get(row, :exact_best_sol, "-")), " *
                "time=$(round(row[:model_total_time], digits = 1))s")
    end
    println("Done: $out")
end

# model.jl (Gurobi) is only loaded when something is going to be solved
if !("--dry-run" in ARGS || "--merge" in ARGS)
    include(joinpath(@__DIR__, "model.jl"))
end

main(ARGS)
