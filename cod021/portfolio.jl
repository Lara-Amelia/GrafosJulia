# =============================================================================
#  portfolio.jl — funções do COD021 (Markowitz nominal e robusto por cenários)
#
#  Modelo nominal:   min x'Σx   s.a.  μ'x ≥ R̄,  1'x = 1,  0 ≤ x ≤ peso_max
#  Modelo cenários:  min t      s.a.  t ≥ x'Σᵏx  (k = 1..K),  mesmas restrições
#
#  As duas versões usam a mesma função (`resolver_minmax`): o nominal é o caso
#  com um único cenário. Cada restrição t ≥ x'Σx é escrita como
#  y = L'x,  ‖y‖² ≤ t,  com Σ = L L' (fatoração espectral): uma restrição
#  quadrática convexa que o Gurobi resolve por barreira (pontos interiores).
#  Requer licença do Gurobi (a acadêmica é gratuita).
# =============================================================================

using CSV, DataFrames, Dates, Statistics, LinearAlgebra, Printf, Random
using JuMP, Gurobi

const DIAS_ANO = 252

# Um único ambiente do Gurobi para a sessão inteira (evita checar a licença a
# cada modelo e repetir a mensagem de boas-vindas).
const GRB_ENV = Ref{Union{Nothing,Gurobi.Env}}(nothing)
function ambiente_gurobi()
    GRB_ENV[] === nothing && (GRB_ENV[] = Gurobi.Env())
    return GRB_ENV[]
end

# -----------------------------------------------------------------------------
# 1. Dados
# -----------------------------------------------------------------------------

"""
    carregar_dados(arquivo; limite_faltantes = 0.5)

Lê um CSV no formato `Date,SP500,RFR,<ticker1>,<ticker2>,...`:
- `SP500`: nível do índice;
- `RFR`: índice acumulado da taxa livre de risco (começa em ≈ 1);
- demais colunas: preços (ajustados) de cada ação; células vazias = sem dado.

Preços negativos seguem a convenção do CRSP (sem negócio no dia, o preço é a
média entre compra e venda, gravada com sinal negativo): usa-se o valor absoluto.
Datas em que mais de `limite_faltantes` das ações estão vazias são descartadas.
"""
function carregar_dados(arquivo::AbstractString; limite_faltantes = 0.5)
    df = CSV.read(arquivo, DataFrame; missingstring = ["", "NA", "NaN"])
    datas = Date.(string.(df.Date))
    tickers = setdiff(names(df), ["Date", "SP500", "RFR"])

    P = Matrix{Union{Missing,Float64}}(missing, nrow(df), length(tickers))
    for (j, tk) in enumerate(tickers)
        col = df[!, tk]
        for i in eachindex(col)
            v = col[i]
            ismissing(v) && continue
            P[i, j] = abs(v isa AbstractString ? parse(Float64, v) : Float64(v))
        end
    end

    frac_falt = vec(mean(ismissing.(P), dims = 2))
    boas = (frac_falt .<= limite_faltantes) .& .!ismissing.(df.SP500) .& .!ismissing.(df.RFR)
    if count(.!boas) > 0
        @info "Descartando $(count(.!boas)) data(s) com dados quase todos faltantes: " *
              join(string.(datas[.!boas]), ", ")
    end

    return (datas  = datas[boas],
            sp500  = Float64.(df.SP500[boas]),
            rfr    = Float64.(df.RFR[boas]),
            tickers = tickers,
            precos = P[boas, :])
end

"""
    preparar_janelas(d; inicio_est, fim_est, fim_teste, max_ativos, semente)

Separa a amostra em janela de estimação [inicio_est, fim_est] e janela de teste
(fim_est, fim_teste]. Mantém só as ações com preço positivo e completo nas duas
janelas (para poder avaliar fora da amostra). Com `tickers`, usa exatamente essa
lista de ações. Devolve retornos simples diários.
"""
function preparar_janelas(d; inicio_est::Date, fim_est::Date, fim_teste::Date,
                          max_ativos = nothing, semente = 1, tickers = nothing)
    idx = findall(t -> inicio_est <= t <= fim_teste, d.datas)
    nE = count(t -> t <= fim_est, d.datas[idx])          # preços na estimação
    nE >= 2 || error("Janela de estimação vazia.")
    length(idx) > nE || error("Janela de teste vazia.")

    completo(j) = all(v -> !ismissing(v) && v > 0, view(d.precos, idx, j))
    if tickers !== nothing                     # lista escolhida pelo usuário
        sel = Int[]
        for tk in tickers
            j = findfirst(==(tk), d.tickers)
            j === nothing && error("Ticker $tk não está no arquivo.")
            completo(j) || error("Ticker $tk não tem dados completos no período.")
            push!(sel, j)
        end
    else
        sel = findall(completo, 1:size(d.precos, 2))
    end
    if max_ativos !== nothing && length(sel) > max_ativos
        sel = sort(shuffle(MersenneTwister(semente), sel)[1:max_ativos])
    end
    isempty(sel) && error("Nenhuma ação com dados completos no período.")

    P  = Float64.(d.precos[idx, sel])
    R  = P[2:end, :] ./ P[1:end-1, :] .- 1                # retornos diários
    sp = d.sp500[idx];  rf = d.rfr[idx]
    rsp = sp[2:end] ./ sp[1:end-1] .- 1
    rrf = rf[2:end] ./ rf[1:end-1] .- 1
    datas = d.datas[idx][2:end]

    E = 1:(nE - 1)                                         # retornos da estimação
    T = nE:size(R, 1)                                      # retornos do teste
    return (tickers = d.tickers[sel],
            RE = R[E, :], RT = R[T, :],
            spE = rsp[E], spT = rsp[T],
            rfE = rrf[E], rfT = rrf[T],
            datasE = datas[E], datasT = datas[T])
end

# -----------------------------------------------------------------------------
# 2. Estimadores de covariância e construção dos cenários
# -----------------------------------------------------------------------------

"""
    ledoit_wolf(R) -> (Σ, intensidade)

Shrinkage de Ledoit & Wolf (2004, J. Multivariate Analysis) em direção à
identidade escalada. `R` é T×n (retornos não anualizados). O resultado é
sempre definido positivo, mesmo com T < n.
"""
function ledoit_wolf(R::AbstractMatrix)
    T, n = size(R)
    X = R .- mean(R, dims = 1)
    S = Symmetric(X' * X / T)
    m = tr(S) / n
    d2 = norm(S - m * I)^2 / n
    soma4 = sum(sum(abs2, view(X, t, :))^2 for t in 1:T)   # Σ_t ‖x_t‖⁴
    b2barra = (soma4 - T * norm(S)^2) / T^2 / n
    b2 = clamp(b2barra, 0.0, d2)
    a2 = d2 - b2
    δ = b2 / d2
    Σ = δ * m * I + (1 - δ) * Matrix(S)
    return Matrix(Symmetric(Σ)), δ
end

"Covariância anualizada de um bloco de retornos (amostral ou com shrinkage)."
function estimar_cov(R; encolher = true)
    Σ = encolher ? ledoit_wolf(R)[1] : cov(R)
    return Matrix(Symmetric(Σ)) .* DIAS_ANO
end

"Volatilidade móvel (desvio-padrão dos últimos `k` retornos)."
function vol_movel(r::AbstractVector, k::Int)
    v = similar(r)
    for t in eachindex(r)
        a = max(firstindex(r), t - k + 1)
        v[t] = t - a + 1 >= 2 ? std(view(r, a:t)) : abs(r[t])
    end
    return v
end

"""
    gerar_cenarios(dados; opções...) -> Vector{Pair{String,Matrix}}

Constrói matrizes de covariância COMPLETAS a partir dos dados (nunca entrada a
entrada), de modo que cada cenário já é simétrico e semidefinido positivo:
- "histórico": a janela inteira;
- "crise" / "calmaria": dias em que a volatilidade móvel do S&P 500 está acima
  do quantil `q_crise` / abaixo do quantil `q_calma`;
- "ano AAAA": cada ano civil com pelo menos `min_obs` dias;
- "bootstrap b": reamostragem em blocos de `bloco` dias (opcional).
"""
function gerar_cenarios(dados; encolher = true, janela_vol = 21, q_crise = 0.75,
                        q_calma = 0.50, anuais = true, min_obs = 120,
                        n_bootstrap = 0, bloco = 21, semente = 1)
    RE = dados.RE
    cen = Pair{String,Matrix{Float64}}[]
    push!(cen, "histórico" => estimar_cov(RE; encolher))

    v = vol_movel(dados.spE, janela_vol)
    crise = v .>= quantile(v, q_crise)
    calma = v .<= quantile(v, q_calma)
    push!(cen, "crise" => estimar_cov(RE[crise, :]; encolher))
    push!(cen, "calmaria" => estimar_cov(RE[calma, :]; encolher))

    if anuais
        anos = year.(dados.datasE)
        for a in unique(anos)
            sel = anos .== a
            count(sel) >= min_obs && push!(cen, "ano $a" => estimar_cov(RE[sel, :]; encolher))
        end
    end

    if n_bootstrap > 0
        rng = MersenneTwister(semente)
        Tn = size(RE, 1)
        for b in 1:n_bootstrap
            linhas = Int[]
            while length(linhas) < Tn
                ini = rand(rng, 1:(Tn - bloco + 1))
                append!(linhas, ini:(ini + bloco - 1))
            end
            push!(cen, "bootstrap $b" => estimar_cov(RE[linhas[1:Tn], :]; encolher))
        end
    end
    return cen
end

# -----------------------------------------------------------------------------
# 3. Otimização
# -----------------------------------------------------------------------------

"""
Maior retorno esperado possível com 1'x = 1 e 0 ≤ x ≤ peso_max: enche os
ativos de maior μ até o limite (solução do LP de retorno máximo).
"""
function retorno_maximo(μ::AbstractVector, peso_max)
    resto, r = 1.0, 0.0
    for i in sortperm(μ, rev = true)
        w = min(peso_max, resto)
        r += w * μ[i];  resto -= w
        resto <= 0 && break
    end
    resto > 1e-12 && error("peso_max pequeno demais: não dá para investir todo o capital.")
    return r
end

"Fator L (n×r) com Σ ≈ L L', via autovalores (funciona também se Σ for singular)."
function fator(Σ::AbstractMatrix; tol = 1e-10)
    E = eigen(Symmetric(Σ))
    λmax = maximum(E.values)
    manter = E.values .> tol * λmax
    return E.vectors[:, manter] .* sqrt.(E.values[manter])'
end

"""
    resolver_minmax(μ, Σs, R̄; peso_max = 1.0)

Resolve  min_x max_k x'Σᵏx  s.a.  μ'x ≥ R̄, 1'x = 1, 0 ≤ x ≤ peso_max.
Com um único Σ, é o Markowitz nominal. Com `R̄ = nothing`, é a carteira de
variância mínima. Devolve os pesos, o pior risco (variância anual) e os pesos
de "pooling" λ de cada cenário (multiplicadores; somam 1; positivos só nos
cenários ativos — Rustem, Becker & Marty, 2000).
"""
function resolver_minmax(μ::AbstractVector, Σs::Vector{<:AbstractMatrix}, Rbar;
                         peso_max = 1.0)
    n = length(μ)
    Ls = [fator(Σ) for Σ in Σs]

    modelo = Model(() -> Gurobi.Optimizer(ambiente_gurobi()))
    set_silent(modelo)
    set_attribute(modelo, "QCPDual", 1)      # pede os multiplicadores das restrições quadráticas
    set_attribute(modelo, "BarQCPConvTol", 1e-9)
    @variable(modelo, 0 <= x[1:n] <= peso_max)
    @variable(modelo, t >= 0)
    @constraint(modelo, sum(x) == 1)
    Rbar === nothing || @constraint(modelo, dot(μ, x) >= Rbar)
    # t ≥ x'Σx = ‖L'x‖²: variáveis auxiliares y = L'x e restrição ‖y‖² ≤ t,
    # que o Gurobi reconhece como quadrática convexa (soma de quadrados).
    risco = ConstraintRef[]
    for L in Ls
        y = @variable(modelo, [1:size(L, 2)])
        @constraint(modelo, y .== L' * x)
        push!(risco, @constraint(modelo, sum(y .^ 2) <= t))
    end
    @objective(modelo, Min, t)
    optimize!(modelo)

    st = termination_status(modelo)
    st in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL, MOI.LOCALLY_SOLVED) ||
        error("Solver terminou com status $st (R̄ inviável? tente um retorno_alvo menor).")

    xv = max.(value.(x), 0.0)
    xv ./= sum(xv)
    # Na convenção do JuMP, o dual de uma restrição "≤" num problema de mínimo é ≤ 0;
    # o peso de pooling do cenário é o seu valor absoluto.
    λ = has_duals(modelo) ? [abs(dual(c)) for c in risco] : fill(NaN, length(risco))
    return (x = xv, pior_risco = objective_value(modelo), λ = λ, status = st)
end

"""
    planos_de_corte(μ, nomes, Σs, R̄; peso_max = 1.0, tol = 1e-7, max_iter = 50)

Resolve o mesmo problema min_x max_k x'Σᵏx por geração de cenários (planos de
corte), em vez de escrever todas as restrições de uma vez:

1. Mestre: `resolver_minmax` só com a lista S de cenários já gerados
   (começa com o primeiro cenário). Seu valor é um limite INFERIOR (LB).
2. Oráculo: para a carteira do mestre, calcula x'Σᵏx em TODOS os cenários e
   pega o maior. Esse é o risco verdadeiro de pior caso: limite SUPERIOR (UB).
3. Se UB* − LB ≤ tol, para. Senão, acrescenta o pior cenário a S e repete.

Devolve a melhor carteira, seu pior risco e o histórico das iterações.
"""
function planos_de_corte(μ::AbstractVector, nomes::Vector{String},
                         Σs::Vector{<:AbstractMatrix}, Rbar;
                         peso_max = 1.0, tol = 1e-7, max_iter = 50)
    S = [1]                                    # índices dos cenários no mestre
    melhor_x, UBstar = Float64[], Inf
    hist = DataFrame(iteracao = Int[], cenarios_no_mestre = String[],
                     LB = Float64[], UB = Float64[], gap = Float64[], pior_cenario = String[])
    for it in 1:max_iter
        mestre = resolver_minmax(μ, Σs[S], Rbar; peso_max)
        x, LB = mestre.x, mestre.pior_risco
        riscos = [dot(x, Σ * x) for Σ in Σs]          # oráculo: varre os cenários
        k = argmax(riscos)
        UB = riscos[k]
        if UB < UBstar
            melhor_x, UBstar = x, UB
        end
        push!(hist, (it, join(nomes[S], ", "), LB, UB, UBstar - LB, nomes[k]))
        if UBstar - LB <= tol * max(1.0, UBstar) || k in S
            break                                   # limites se encontraram
        end
        push!(S, k)                                 # corte: novo cenário no mestre
    end
    return (x = melhor_x, pior_risco = UBstar, historico = hist)
end

"""
    imprimir_cortes(hist)

Imprime a tabela de iterações dos planos de corte: limite inferior (LB, valor do
mestre), limite superior (UB, pior risco da carteira atual), gap = UB* − LB
(UB* = melhor UB até a iteração) e gap relativo.
"""
function imprimir_cortes(hist)
    @printf("%4s  %-34s %10s %10s %10s %8s  %s\n", "it.", "cenários no mestre", "LB", "UB",
            "gap", "gap %", "pior cenário")
    for r in eachrow(hist)
        mestre = length(r.cenarios_no_mestre) > 34 ? first(r.cenarios_no_mestre, 31) * "..." :
                 r.cenarios_no_mestre
        @printf("%4d  %-34s %10.5f %10.5f %10.5f %7.2f%%  %s\n", r.iteracao, mestre,
                r.LB, r.UB, r.gap, 100 * r.gap / (r.LB + r.gap), r.pior_cenario)
    end
end

"""
    cenarios_estresse(Σ, tickers, setores; fator = 1.5)

Cenários de estresse por setor: em cada um, as volatilidades das ações de um
setor são multiplicadas por `fator`, Σˢ = DₛΣDₛ (Dₛ diagonal). Cada cenário
continua sendo uma covariância válida (PSD), e cada um prejudica carteiras
diferentes — por isso eles COMPETEM entre si.
"""
function cenarios_estresse(Σ, tickers, setores; fator = 1.5)
    cen = Pair{String,Matrix{Float64}}["histórico" => Σ]
    for (setor, acoes) in setores
        d = [t in acoes ? fator : 1.0 for t in tickers]
        push!(cen, "estresse $setor" => Diagonal(d) * Σ * Diagonal(d))
    end
    return cen
end

# -----------------------------------------------------------------------------
# 4. Avaliação
# -----------------------------------------------------------------------------

"Desempenho de uma série de retornos diários (retorno e vol anualizados)."
function desempenho_serie(r::AbstractVector, rf::AbstractVector)
    riqueza = cumprod(1 .+ r)
    pico = accumulate(max, riqueza)
    return (retorno = riqueza[end]^(DIAS_ANO / length(r)) - 1,
            vol = std(r) * sqrt(DIAS_ANO),
            sharpe = mean(r .- rf) / std(r) * sqrt(DIAS_ANO),
            max_drawdown = maximum(1 .- riqueza ./ pico),
            pior_dia = minimum(r))
end

"""
    ganhos_reais(x, R; capital = 100.0)

Ganhos efetivos de "comprar no início e manter" com pesos `x` e retornos
diários `R` (T×n). Cada ativo i rende Gᵢ = Π(1 + rᵢₜ) − 1 no período, e o
ganho da carteira é exatamente Σᵢ xᵢ·Gᵢ: a contribuição de cada ativo é xᵢ·Gᵢ.
Devolve também a evolução diária do patrimônio, começando em `capital`.
"""
function ganhos_reais(x::AbstractVector, R::AbstractMatrix; capital = 100.0)
    fatores = cumprod(1 .+ R, dims = 1)              # crescimento acumulado de cada ativo
    G = vec(fatores[end, :]) .- 1                    # retorno no período, por ativo
    contrib = x .* G
    return (retorno_ativo = G, contribuicao = contrib, total = sum(contrib),
            patrimonio = capital .* (fatores * x))
end

"Desempenho fora da amostra com pesos constantes (rebalanceamento diário)."
desempenho(x::AbstractVector, R::AbstractMatrix, rf::AbstractVector) =
    desempenho_serie(R * x, rf)

"Número de ativos com peso > `tol` e número efetivo 1/Σx²."
diversificacao(x; tol = 1e-4) = (count(>(tol), x), 1 / sum(abs2, x))