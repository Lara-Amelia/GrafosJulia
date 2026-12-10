include("src/graph.jl")
include("src/params.jl")

pm::Dict{String,Any} = Dict{String,Any}()
g::myGraph = myGraph(0,0)

if abspath(PROGRAM_FILE) == @__FILE__
    pm = parse_commandline()
    g = readGraph(pm["filein"])
    if g.n < pm["min_vertices"] || pm["max_vertices"] < g.n
        exit(0)
    end
end

include("src/cuts.jl")
include("src/cut3.jl")
include("src/model.jl")
include("src/set.jl")
include("src/validation.jl")

function selectModel(g::myGraph,pm::Dict{String,Any})
    mdl = devnull
    y = devnull
    order = devnull
    clique_edge_cover = get_clique_edge_cover_function(pm["cover_function"])
    
    if pm["option"] == "PURE" mdl, y = repFormulation(g,clique_edge_cover)
    elseif pm["option"] == "PUREN"
        mdl, y = repFormulation(g,clique_edge_cover)
        set_optimizer_attribute(mdl, "NodeLimit", 1)
    elseif pm["option"] == "MAX"
        order = maxDegreeOrdering(g)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    elseif pm["option"] == "MAX2"
        g2 = N2(g)
        order = maxDegreeOrdering(g2)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    elseif pm["option"] == "MIN"
        order = minDegreeOrdering(g)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    elseif pm["option"] == "DMAX"
        order = maxDynamicDegreeOrdering(g)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    elseif pm["option"] == "MAXN"
        order = maxDegreeOrdering(g)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
        set_optimizer_attribute(mdl, "NodeLimit", 1)
    elseif pm["option"] == "STD"
        mdl, y = STDFormulation(g, clique_edge_cover)
    elseif pm["option"] == "STDN"
        mdl, y = STDFormulation(g, clique_edge_cover)
        set_optimizer_attribute(mdl, "NodeLimit", 1)
    elseif pm["option"] == "CSEQ"
        order = clique_ordering(g, max_clique)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    elseif pm["option"] == "ONECMAX"
        order = maxDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    elseif pm["option"] == "ONECDMAX"
        order = maxDynamicDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique,true)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    elseif pm["option"] == "GCSEQ"
        order = clique_ordering(g, max_clique_greedy)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    elseif pm["option"] == "ONEGCMAX"
        order = maxDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique_greedy)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    elseif pm["option"] == "ONEGCDMAX"
        order = [0 for i in 1:g.n]
        order = one_clique_ordering(g, order, max_clique_greedy,true)
        mdl, y = arepFormulation(g, order, clique_edge_cover)
    else
        println("ERRO OPÇÂO INVALIDA!")
        exit(1)
    end
    
    return mdl,y,order
end

function main()
    global pm
    global g
    print_args(pm)
    
    fin = open(pm["filein"],"r")
    close(fin)

    fsol = open("SOLUTIONS.txt", "a")

    mdl,y,order = selectModel(g,pm)

    set_optimizer_attribute(mdl, "MemLimit", pm["memlimit"])
    set_optimizer_attribute(mdl, "TimeLimit", pm["timelimit"])
    set_optimizer_attribute(mdl, "Threads", pm["threads"])

    cuts = 0

    if pm["cut"]==0
        optimize!(mdl)
    elseif pm["cut"]==1
        cuts = optimizeWithCut1(g,mdl,pm,order,y)
    elseif pm["cut"]==2
        cuts = optimizeWithCut2(g,mdl,pm,order,y)
    elseif pm["cut"]==3
        cuts = optimizeWithCut3(g,mdl,pm,order,y)
        # mudar o modelo ou algo assim pro abaixo funcionar
        # ou criar fluxo alternativo
    end
    

    fout = open(pm["fileout"], "a")
    status = termination_status(mdl)
    if status==MEMORY_LIMIT
        println("Memory limit!")

        write(fout, pm["filein"])
        solvertime = solve_time(mdl)

        println("Solver time = ",solvertime)
        write(fout, ";-;-;-;-;memlimit;-\n")
        close(fout)
        
        return 0
    end

    ret_value = devnull

    if pm["option"] in ["PURE", "PUREN"]
        ret_value = REPval(y, g, g.n)
    elseif pm["option"] in ["STD", "STDN"]
        ret_value = STDval(y, g, g.n)
    else
        ret_value = AREPval(y, g, g.n, order)    
    end

    bestsol = round(objective_value(mdl))
    println("bestsol = ", bestsol)
    gap = relative_gap(mdl)
    bestbound = objective_bound(mdl)
    println("bestbound = ", bestbound)
    solvernodes = node_count(mdl)
    println("Nodes = ", solvernodes)
    solvertime = solve_time(mdl)
    println("Solver time = ",solvertime)
    println("# of User cuts = ",cuts)
    
    if status==TIME_LIMIT
        solvertime = "timeout"
    end

    write(fout, pm["filein"])
    write(fout, ";$bestsol;$bestbound;$gap;$solvernodes;$solvertime;$cuts\n")
    close(fout)
    return ret_value
end

if abspath(PROGRAM_FILE) == @__FILE__
    return main()
end
