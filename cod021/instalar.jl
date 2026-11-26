# Rode uma vez:  julia instalar.jl
# Instala os pacotes usados por main.jl (CSV, DataFrames, JuMP, Gurobi)
# num ambiente próprio desta pasta.
import Pkg
Pkg.activate(@__DIR__)
Pkg.add(["CSV", "DataFrames", "JuMP", "Gurobi"])
# O Gurobi.jl baixa o executável do Gurobi automaticamente, mas é preciso ter
# uma licença válida (a acadêmica é gratuita: https://www.gurobi.com/academia/).
# Depois de obtê-la, rode `grbgetkey <sua-chave>` uma vez no terminal.
Pkg.precompile()
println("Pacotes instalados. Agora rode:  julia --project=. main.jl")