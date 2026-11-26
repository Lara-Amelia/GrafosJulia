# =============================================================================
#  orcamento.jl — incerteza ORÇAMENTÁRIA (Bertsimas & Sim) nas entradas de Σ
#
#  ATENÇÃO: este modelo é ILUSTRATIVO. Ele pode ser escrito e resolvido, mas não
#  é um modelo válido de incerteza para covariâncias (ver EXPLICACAO_ORCAMENTO.md):
#    1. o problema deixa de ser convexo (coeficientes viram produtos x_i x_j);
#    2. o adversário escolhe matrizes que NÃO são covariâncias (não PSD);
#    3. impor PSD tiraria o sentido de Γ;
#    4. a garantia probabilística supõe erros independentes, o que é falso.
#
#  Conjunto (um orçamento só, sobre o triângulo superior, i ≤ j):
#     σ_ij = σ⁰_ij + δ_ij z_ij,   |z_ij| ≤ 1,   Σ |z_ij| ≤ Γ,   σ_ji = σ_ij
#
#  Requer portfolio.jl (incluído antes).
# =============================================================================

"""
Limite inferior certificado pelo Gurobi. Em problemas não convexos ele vem do
branch-and-bound (ObjBound); se o problema for convexo e contínuo, esse atributo
não existe e o valor ótimo já é o limite.
"""
function limite_inferior(modelo)
    try
        return objective_bound(modelo)
    catch
        return objective_value(modelo)
    end
end

"Pares (i, j) com i ≤ j: as m = n(n+1)/2 entradas distintas de Σ."
pares_triangulo(n) = [(i, j) for i in 1:n for j in i:n]

"""
    desvios_orcamento(Σ0; T_delta = 36)

Desvio máximo de cada entrada: dois desvios-padrão do estimador amostral,
δ_ij = 2·√((σ_ii σ_jj + σ_ij²) / T_delta). `T_delta` é o número de observações
"equivalente": 36 corresponde a 3 anos de dados mensais, como na instância do
relatório. Com os 1.254 dias da janela, os desvios ficam tão pequenos que todo
vértice continua PSD e o problema do modelo nem aparece.
"""
desvios_orcamento(Σ0; T_delta = 36) =
    2 .* sqrt.((diag(Σ0) * diag(Σ0)' .+ Σ0 .^ 2) ./ T_delta)

"Matriz com +δ_ij nas entradas escolhidas (e simétricas), com pesos z."
function perturbar(Σ0, δ, entradas::Vector{Tuple{Int,Int}}, z::Vector{Float64})
    Σ = copy(Σ0)
    for ((i, j), zij) in zip(entradas, z)
        Σ[i, j] += δ[i, j] * zij
        i != j && (Σ[j, i] += δ[i, j] * zij)
    end
    return Σ
end

"""
    adversario_orcamento(x, Σ0, δ, Γ) -> (Σ*, risco, entradas, frações)

Pior Σ do conjunto para a carteira x (exato, guloso): o "dano" de cada
entrada é c_ij = κ_ij δ_ij |x_i x_j| (κ = 2 fora da diagonal, 1 na diagonal);
o adversário põe no máximo as ⌊Γ⌋ entradas de maior dano e uma fração da seguinte.
É a mesma conta que Bertsimas & Sim dualizam.
"""
function adversario_orcamento(x, Σ0, δ, Γ)
    n = length(x)
    P = pares_triangulo(n)
    dano = [(i == j ? 1.0 : 2.0) * δ[i, j] * abs(x[i] * x[j]) for (i, j) in P]
    ordem = sortperm(dano, rev = true)
    entradas, fracoes = Tuple{Int,Int}[], Float64[]
    resto = Float64(Γ)
    for k in ordem
        resto <= 1e-12 && break
        f = min(1.0, resto)
        (i, j) = P[k]
        push!(entradas, P[k])
        push!(fracoes, f * (x[i] * x[j] >= 0 ? 1.0 : -1.0))
        resto -= f
    end
    Σs = perturbar(Σ0, δ, entradas, fracoes)
    return (Σ = Σs, risco = dot(x, Σs * x), entradas = entradas, fracoes = fracoes)
end

"""
    mestre_global(μ, Σs, R̄; peso_max = 1.0, limite_tempo = 120)

Mestre do método de planos de corte: min t s.a. t ≥ x'Σᵏx para as matrizes
da lista. Como algumas Σᵏ podem ser INDEFINIDAS, as restrições podem ser não
convexas; o Gurobi é usado com NonConvex = 2 (branch-and-bound espacial,
ótimo global). Devolve também o limite inferior certificado (objective_bound).
"""
function mestre_global(μ, Σs, Rbar; peso_max = 1.0, limite_tempo = 120)
    n = length(μ)
    modelo = Model(() -> Gurobi.Optimizer(ambiente_gurobi()))
    set_silent(modelo)
    set_attribute(modelo, "NonConvex", 2)
    set_attribute(modelo, "TimeLimit", limite_tempo)
    set_attribute(modelo, "MIPGap", 1e-6)
    @variable(modelo, 0 <= x[1:n] <= peso_max)
    @variable(modelo, t >= 0)
    @constraint(modelo, sum(x) == 1)
    @constraint(modelo, dot(μ, x) >= Rbar)
    for Σ in Σs
        @constraint(modelo, x' * Matrix(Symmetric(Σ)) * x <= t)
    end
    @objective(modelo, Min, t)
    optimize!(modelo)
    st = termination_status(modelo)
    has_values(modelo) || error("Mestre sem solução (status $st).")
    xv = max.(value.(x), 0.0);  xv ./= sum(xv)
    return (x = xv, t = objective_value(modelo), LB = limite_inferior(modelo), status = st)
end

"""
    planos_de_corte_orcamento(μ, Σ0, δ, Γ, R̄; tol, max_iter, tickers)

Geração de cenários para o conjunto orçamentário (que tem C(m, Γ) vértices):
1. mestre global com a lista de matrizes já geradas (começa com Σ⁰) → LB;
2. adversário guloso exato para a carteira do mestre → UB e nova matriz Σ*;
3. para quando UB* − LB ≤ tol; senão, Σ* entra na lista.
Registra, a cada iteração, o menor autovalor de Σ*: se for negativo, o
adversário escolheu uma matriz que não é uma covariância.
"""
function planos_de_corte_orcamento(μ, Σ0, δ, Γ, Rbar; tol = 1e-6, max_iter = 60,
                                   tickers = nothing, peso_max = 1.0)
    n = length(μ)
    nome(i) = tickers === nothing ? string(i) : tickers[i]
    lista = Matrix{Float64}[Σ0]
    melhor_x, UBstar, LB = Float64[], Inf, 0.0
    hist = DataFrame(iteracao = Int[], LB = Float64[], UB = Float64[], gap = Float64[],
                     menor_autovalor = Float64[], psd = Bool[], entradas_atacadas = String[])
    for it in 1:max_iter
        m = mestre_global(μ, lista, Rbar; peso_max)
        LB = m.LB
        adv = adversario_orcamento(m.x, Σ0, δ, Γ)
        if adv.risco < UBstar
            melhor_x, UBstar = m.x, adv.risco
        end
        λmin = eigmin(Symmetric(adv.Σ))
        ataque = join(["($(nome(i)),$(nome(j)))" for (i, j) in adv.entradas], " ")
        push!(hist, (it, LB, adv.risco, UBstar - LB, λmin, λmin >= -1e-10, ataque))
        UBstar - LB <= tol * max(1.0, UBstar) && break
        push!(lista, adv.Σ)
    end
    return (x = melhor_x, pior_risco = UBstar, LB = LB, historico = hist, lista = lista)
end

"""
    dual_direto_orcamento(μ, Σ0, δ, Γ, R̄; limite_tempo = 300)

Forma R1: a contraparte robusta obtida pela dualidade de Bertsimas & Sim,
    min  x'Σ⁰x + Γ q + Σ p_ij
    s.a. p_ij + q ≥ κ_ij δ_ij x_i x_j   (BILINEAR: não convexa)
         μ'x ≥ R̄, 1'x = 1, x ≥ 0, p, q ≥ 0
resolvida globalmente pelo Gurobi (NonConvex = 2). Deve dar o mesmo valor
que os planos de corte.
"""
function dual_direto_orcamento(μ, Σ0, δ, Γ, Rbar; limite_tempo = 300, peso_max = 1.0)
    n = length(μ)
    P = pares_triangulo(n)
    modelo = Model(() -> Gurobi.Optimizer(ambiente_gurobi()))
    set_silent(modelo)
    set_attribute(modelo, "NonConvex", 2)
    set_attribute(modelo, "TimeLimit", limite_tempo)
    set_attribute(modelo, "MIPGap", 1e-6)
    @variable(modelo, 0 <= x[1:n] <= peso_max)
    @variable(modelo, q >= 0)
    @variable(modelo, p[1:length(P)] >= 0)
    @constraint(modelo, sum(x) == 1)
    @constraint(modelo, dot(μ, x) >= Rbar)
    for (k, (i, j)) in enumerate(P)
        κ = i == j ? 1.0 : 2.0
        @constraint(modelo, p[k] + q >= κ * δ[i, j] * x[i] * x[j])
    end
    @objective(modelo, Min, x' * Matrix(Symmetric(Σ0)) * x + Γ * q + sum(p))
    optimize!(modelo)
    has_values(modelo) || error("Sem solução (status $(termination_status(modelo))).")
    xv = max.(value.(x), 0.0);  xv ./= sum(xv)
    return (x = xv, valor = objective_value(modelo), LB = limite_inferior(modelo),
            status = termination_status(modelo))
end

"Fração de vértices (sorteados) do conjunto orçamentário que NÃO são PSD."
function fracao_vertices_invalidos(Σ0, δ, Γ::Integer; amostras = 2000, semente = 1)
    rng = MersenneTwister(semente)
    P = pares_triangulo(size(Σ0, 1))
    ruins = 0
    for _ in 1:amostras
        S = P[randperm(rng, length(P))[1:Γ]]
        ruins += eigmin(Symmetric(perturbar(Σ0, δ, S, ones(Γ)))) < 0
    end
    return ruins / amostras
end