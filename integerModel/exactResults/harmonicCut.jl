include("src/graph.jl")
include("src/set.jl")
include("src/model.jl")
include("src/validation.jl")
include("src/cuts.jl")

mutable struct Param
    filein::String
    fileout::String
    option::String
    greedy::String
    all::String
end


function readParam(x)
    if length(x) == 3 return Param(x[1],x[2],x[3],"","") end
    if length(x) >= 5 return Param(x[1], x[2], x[3], x[4], x[5]) end
    return Param("grafo1.col", "saida.txt", "NO","","")
end


pm = readParam(ARGS)
println(pm)


if pm.option == "NO"
    println("INVALID NUMBER OF ARGUMENTS!")
else
    mdl = devnull
    y = devnull
    order = devnull
    fin = open(pm.filein,"r")
    fout = open(pm.fileout, "a")
    println(pm.filein)
    g = readGraph(fin)
    close(fin)
    

    fsol = open("SOLUTIONS.txt", "a")


    if pm.option == "PURE"
        (aux, auxy) = repFormulation(g)
        mdl = aux
        y = auxy
    elseif pm.option == "PUREN"
        (aux, auxy) = repFormulation(g)
        set_optimizer_attribute(aux, "NodeLimit", 1)
        mdl = aux
        y = auxy
    elseif pm.option == "ASS"
        order = maxDegreeOrdering(g)
        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy
    elseif pm.option == "ASS2"
        g2 = N2(g)
        order = maxDegreeOrdering(g2)
        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy
    elseif pm.option == "ASSMIN"
        order = minDegreeOrdering(g)
        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy
    elseif pm.option == "ASSDMAX"
        order = maxDynamicDegreeOrdering(g)
        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy
    elseif pm.option == "ASSN"
        order = maxDegreeOrdering(g)
        (aux, auxy) = arepFormulation(g, order, true)
        set_optimizer_attribute(aux, "NodeLimit", 1)
        mdl = aux
        y = auxy
    elseif pm.option == "STDN"
        (aux, auxy) = STDFormulation(g)
        set_optimizer_attribute(aux, "NodeLimit", 1)
        mdl = aux
        y = auxy

    elseif pm.option == "CSEQ"
        order = clique_ordering(g, max_clique)
        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy
    elseif pm.option == "ONECMAX"
        order = maxDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique)
        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy
    elseif pm.option == "ONECDMAX"
        order = maxDynamicDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique)
        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy

    elseif pm.option == "GCSEQ"
        order = clique_ordering(g, max_clique_greedy)

        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy
    elseif pm.option == "ONEGCMAX"
        order = maxDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique_greedy)
        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy
    elseif pm.option == "ONEGCDMAX"
        order = maxDynamicDegreeOrdering(g)
        order = one_clique_ordering(g, order, max_clique_greedy)
        (aux, auxy) = arepFormulation(g, order, true)
        mdl = aux
        y = auxy
    
    else
        println("ERRO OPÇÂO INVALIDA!")
        exit(1)
        (aux, auxy) = STDFormulation(g)
        mdl = aux
        y = auxy
    end

    #open("model.lp", "w") do f
    #    print(f, mdl)
    #end

    set_optimizer_attribute(mdl, "MemLimit", 18)
    set_optimizer_attribute(mdl, "TimeLimit", 3600)
    set_optimizer_attribute(mdl, "Threads", 1)

    cuts = 0

    if length(ARGS)>3
        cuts = run(g,mdl,pm,order,auxy)
        # optimizeWithCuts(g,mdl,pm,order,y)
    else
        set_silent(mdl)
        optimize!(mdl)
    end
    ret_value = 0

    status = termination_status(mdl)
    if status==MEMORY_LIMIT
        println("Memory limit!")

        write(fout, pm.filein)

        solvertime = solve_time(mdl)
        println("Solver time = ",solvertime)
        # write(fout, ";-;-;-;-;memlimit\n")
        write(fout, ";-;memlimit;-\n")
        
        close(fout)

        return 0
    end

    #solution_summary(mdl)
    
    #if is_solved_and_feasible(mdl)

		if pm.option == "PURE"
		    ret_value = REPval(y, g, g.n)
		elseif pm.option == "STD"
		    ret_value = STDval(y, g, g.n)
		else
            # if pm.option == "ASS" || pm.option == "ASSMIN" || pm.option == "ASSDMAX"
		    # ret_value = AREPval(y, g, g.n, order)    
		# else
		    # println("OK")
		end

		bestsol = objective_value(mdl)
		println("bestsol = ", bestsol)
		# gap = relative_gap(mdl)
		# bestbound = objective_bound(mdl)
		# println("bestbound = ", bestbound)
		# solvernodes = node_count(mdl)
		# println("Nodes = ", solvernodes)
		solvertime = solve_time(mdl)
		println("Solver time = ",solvertime)
        println("# of cuts = " ,cuts)
        
        if status==TIME_LIMIT
            solvertime = "timeout"
        end

		write(fout, pm.filein)
		# write(fout, ";$bestsol;$bestbound;$gap;$solvernodes;$solvertime\n")
        write(fout,";$bestsol;$solvertime;$cuts\n");
		close(fout)
		return ret_value
		
	#else
	#	write(fout, pm.filein)
	#	write(fout, ";-2;-2;-2;-2;-2\n")
	#	close(fout)
	#end
	return 0
end
