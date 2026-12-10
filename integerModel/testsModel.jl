# Experiments: Integer Programming Model for the Lower Bound Problem (Gurobi)
#
# Finds every .col file under the instance root (skipping some folders), filters
# by the n / p / v values in the file name (same rule as the BRKGA script), solves
# the model, and appends ONE ROW TO THE CSV AS SOON AS EACH RUN FINISHES, so
# nothing is lost if the script stops in the middle.
#
# Usage:
#   julia run_tests.jl                    (instance root = parent folder of this script)
#   julia run_tests.jl path/to/instances  (any other root folder)
#
# Re-running continues where it stopped: runs already in the CSV are skipped
# (set SKIP_DONE = false to redo everything).

using CSV
using DataFrames
using Dates
using Printf

include(joinpath(@__DIR__, "model.jl"))

# ===========================================================================
# CONFIGURATION
# ===========================================================================

# Instance filters (nothing = no filter). Values are read from the file name:
# n<number>, p<number>, v<number>, e.g. "grafo_n500_p10_v2.col".
const FILTER_N = [100, 500, 1000]          # e.g. [500]
const FILTER_P = [1, 3, 5, 10]          # e.g. [1, 3, 5, 10, 20, 30, 40]
const FILTER_V = nothing          # e.g. [1, 2]

# Only keep files whose path contains AT LEAST ONE of these folder names
# (nothing = keep all). E.g. ["simples"] to run only the simple-graph folder.
const INCLUDE_DIRS = nothing

const SKIP_DIRS  = ["testesSBPO", "testesCSV", "LATEX"]   # folders ignored in the search
const EXTENSIONS = [".col"]

# Test settings
const N_REPETITIONS  = 1          # the ILP is deterministic; >1 only to measure time variance
const TIME_LIMIT     = 1800.0      # seconds per run
const THREADS        = 0          # 0 = Gurobi default (all cores); 1 = fairer time comparison
const CONFLICT_MODES = [true]     # [true, false] runs with AND without the independent-set constraint
const CONFLICT_FORM  = :edge      # :edge (as in the text) or :neighborhood (smaller, for dense graphs)
const REDUCE_BINS    = true       # speed-ups (see lower_bound.jl); set all three
const LB_CUT         = true       #   to false to run exactly the model in the text
const WARM_START     = true
const WARMUP         = true       # solve the smallest instance once first (Julia compilation time
                                  # would otherwise be counted in the first run)
const SKIP_DONE      = true       # skip runs that are already in the CSV

const CSV_PATH = joinpath(@__DIR__, "results_lower_bound.csv")

# ===========================================================================
# Helpers
# ===========================================================================

function find_instances(root::AbstractString)
    files = String[]
    for (dir, _, fs) in walkdir(root)
        any(s -> occursin(s, dir), SKIP_DIRS) && continue
        if INCLUDE_DIRS !== nothing
            parts = splitpath(relpath(dir, root))
            any(s -> s in parts, INCLUDE_DIRS) || continue
        end
        for f in fs
            any(ext -> endswith(f, ext), EXTENSIONS) && push!(files, joinpath(dir, f))
        end
    end
    return files
end

# value of n / p / v in the file name (-1 if absent)
function name_param(fname::AbstractString, letter::Char)
    m = match(Regex("$(letter)(\\d+)"), fname)
    return m === nothing ? -1 : parse(Int, m.captures[1])
end

passes(filter, value) = filter === nothing || value in filter

yesno(b) = b === missing ? missing : (b ? "yes" : "no")

# (path, conflicts, rep) of the runs already saved without error
function load_done(path::AbstractString)
    done = Set{Tuple{String,String,Int}}()
    (SKIP_DONE && isfile(path)) || return done
    for r in CSV.File(path; silencewarnings = true)
        string(r.status) == "ERROR" && continue
        push!(done, (string(r.path), string(r.conflicts), Int(r.rep)))
    end
    return done
end

# Appends one row; writes the header only when the file does not exist yet.
function append_row(path::AbstractString, row::NamedTuple)
    CSV.write(path, DataFrame([row]); append = isfile(path))
end

get_or_missing(res, field::Symbol) = res === nothing ? missing : getfield(res, field)

function make_row(; file, n_param, p_param, v_param, n, m, m_declared, d,
                    conflicts, rep, res, total_time, error_msg)
    nv = n === missing ? missing : n
    density = (n === missing || n < 2) ? missing : round(2m / (n * (n - 1)), digits = 4)
    return (
        timestamp      = Dates.format(now(), "yyyy-mm-dd HH:MM:SS"),
        instance       = basename(file),
        path           = file,
        n_param        = n_param,
        p_param        = p_param,
        v_param        = v_param,
        vertices       = nv,
        edges          = m,
        edges_declared = m_declared,
        density        = density,
        sum_degree     = d === missing ? missing : sum(d),
        max_degree     = (d === missing || isempty(d)) ? missing : maximum(d),
        conflicts      = yesno(conflicts),
        conflict_form  = string(CONFLICT_FORM),
        speedups       = yesno(REDUCE_BINS || LB_CUT || WARM_START),
        rep            = rep,
        status         = res === nothing ? "ERROR" : res.status,
        timeout        = yesno(get_or_missing(res, :timeout)),
        optimal        = yesno(get_or_missing(res, :optimal)),
        q              = get_or_missing(res, :q),
        k              = get_or_missing(res, :k),
        z              = get_or_missing(res, :z),
        best_bound     = get_or_missing(res, :best_bound),
        gap            = get_or_missing(res, :gap),
        lb_trivial     = get_or_missing(res, :lb_trivial),
        ub_greedy      = get_or_missing(res, :ub_greedy),
        n_bins         = get_or_missing(res, :n_bins),
        nodes          = get_or_missing(res, :nodes),
        n_vars         = get_or_missing(res, :n_vars),
        n_cons         = get_or_missing(res, :n_cons),
        build_time     = get_or_missing(res, :build_time),
        solve_time     = get_or_missing(res, :solve_time),
        total_time     = total_time,
        time_limit     = TIME_LIMIT,
        threads        = THREADS,
        error          = error_msg,
    )
end

run_model(n, E, conflicts; time_limit = TIME_LIMIT) = solve_lower_bound(n, E;
    conflicts     = conflicts,
    conflict_form = CONFLICT_FORM,
    time_limit    = time_limit,
    threads       = THREADS,
    reduce_bins   = REDUCE_BINS,
    lb_cut        = LB_CUT,
    warm_start    = WARM_START,
    verbose       = false)

# ===========================================================================
# Main
# ===========================================================================

function main()
    root = isempty(ARGS) ? dirname(@__DIR__) : ARGS[1]
    println("Instance root: ", root)

    all_files = filter(find_instances(root)) do f
        name = basename(f)
        passes(FILTER_N, name_param(name, 'n')) &&
        passes(FILTER_P, name_param(name, 'p')) &&
        passes(FILTER_V, name_param(name, 'v'))
    end

    if isempty(all_files)
        println("WARNING: no .col file matches the filters.")
        return
    end

    # smallest instances first
    sort!(all_files, by = f -> (name_param(basename(f), 'n'), name_param(basename(f), 'p'),
                                name_param(basename(f), 'v'), basename(f)))
    println("Instances after filtering: ", length(all_files))
    println("Results file: ", CSV_PATH)

    done = load_done(CSV_PATH)

    if WARMUP
        try
            n0, E0, _ = read_dimacs(all_files[1])
            run_model(n0, E0, first(CONFLICT_MODES); time_limit = 10.0)
            println("Warm-up done.")
        catch err
            println("Warm-up failed (continuing): ", sprint(showerror, err))
        end
    end

    for (idx, file) in enumerate(all_files)
        name = basename(file)
        n_param = name_param(name, 'n')
        p_param = name_param(name, 'p')
        v_param = name_param(name, 'v')
        println("\n[$idx/$(length(all_files))] $name")

        # read the graph
        graph = nothing
        read_error = ""
        try
            graph = read_dimacs(file)
        catch err
            read_error = sprint(showerror, err)
        end

        if graph === nothing
            println("   ERROR reading file: ", read_error)
            append_row(CSV_PATH, make_row(; file, n_param, p_param, v_param,
                n = missing, m = missing, m_declared = missing, d = missing,
                conflicts = missing, rep = 0, res = nothing,
                total_time = 0.0, error_msg = read_error))
            continue
        end

        n, E, m_declared = graph
        d = length.(adjacency(n, E))

        for conflicts in CONFLICT_MODES, rep in 1:N_REPETITIONS
            if (file, yesno(conflicts), rep) in done
                println("   conflicts=$(yesno(conflicts)) rep=$rep already in CSV, skipping")
                continue
            end

            res = nothing
            error_msg = ""
            t0 = time()
            try
                res = run_model(n, E, conflicts)
            catch err
                error_msg = sprint(showerror, err)
            end
            total_time = time() - t0

            row = make_row(; file, n_param, p_param, v_param,
                n, m = length(E), m_declared, d,
                conflicts, rep, res, total_time, error_msg)
            append_row(CSV_PATH, row)      # saved right after each run

            if res === nothing
                println("   conflicts=$(yesno(conflicts)) rep=$rep -> ERROR: $error_msg")
            else
                @printf("   conflicts=%s rep=%d -> q=%s | status=%s | bound=%s | %.2fs\n",
                        yesno(conflicts), rep, string(res.q), res.status,
                        string(res.best_bound), total_time)
            end

            res = nothing
            GC.gc()
        end
    end

    println("\nDone. Results in ", CSV_PATH)
end

main()