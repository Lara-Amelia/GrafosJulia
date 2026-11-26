# =============================================================================
#  main.jl — COD021: Markowitz nominal × Markowitz robusto por cenários
#
#  Uso (na pasta deste arquivo):
#     julia instalar.jl                 # só na primeira vez
#     julia --project=. main.jl
#
#  Ajuste as opções em CONFIG abaixo.
# =============================================================================

include("portfolio.jl")

const CONFIG = (
    arquivo          = joinpath(@__DIR__, "spData.csv"),
    inicio_estimacao = Date(2020, 8, 21),   # janela usada para estimar μ e Σ
    fim_estimacao    = Date(2025, 8, 21),
    fim_teste        = Date(2026, 8, 21),   # avaliação fora da amostra: (fim_est, fim_teste]
    max_ativos       = nothing,             # ex.: 100 para uma amostra aleatória menor
    semente          = 1,
    retorno_alvo     = :igual,              # R̄: :igual = retorno esperado da carteira 1/N;
                                            #     ou um número (ex.: 0.15 para 15% a.a.)
    peso_max         = 1.0,                 # limite por ativo (1.0 = sem limite)
    encolher         = false,               # true: Ledoit–Wolf; false: covariância amostral pura
                                            # (atenção: com 578 ações, cenários com menos dias
                                            #  que ações ficam singulares)
    anuais           = true,                # um cenário por ano civil
    n_bootstrap      = 0,                   # cenários extras por bootstrap em blocos
    pasta_saida      = joinpath(@__DIR__, "resultados"),
)

pct(v) = @sprintf("%6.2f%%", 100v)

function principal(cfg)
    # ---------------------------------------------------------------- dados
    println("="^78, "\n1. Dados\n", "="^78)
    d = carregar_dados(cfg.arquivo)
    D = preparar_janelas(d; inicio_est = cfg.inicio_estimacao, fim_est = cfg.fim_estimacao,
                         fim_teste = cfg.fim_teste, max_ativos = cfg.max_ativos,
                         semente = cfg.semente)
    n = length(D.tickers)
    @printf("Ações no arquivo: %d | com dados completos nas duas janelas: %d\n",
            length(d.tickers), n)
    @printf("Estimação: %s a %s (%d retornos diários)\n",
            D.datasE[1], D.datasE[end], size(D.RE, 1))
    @printf("Teste:     %s a %s (%d retornos diários)\n",
            D.datasT[1], D.datasT[end], size(D.RT, 1))

    μ = vec(mean(D.RE, dims = 1)) .* DIAS_ANO

    # ---------------------------------------------------------- cenários
    println("\n", "="^78, "\n2. Cenários (matrizes completas)\n", "="^78)
    cen = gerar_cenarios(D; encolher = cfg.encolher, anuais = cfg.anuais,
                         n_bootstrap = cfg.n_bootstrap, semente = cfg.semente)
    nomes = first.(cen);  Σs = last.(cen)
    Σnom = Σs[1]                                   # cenário "histórico"
    @printf("%-14s %12s %14s\n", "cenário", "vol. média", "menor autoval.")
    for (nm, Σ) in cen
        @printf("%-14s %12s %14.2e\n", nm, pct(mean(sqrt.(diag(Σ)))),
                eigmin(Symmetric(Σ)))
    end

    # ------------------------------------------------------- retorno mínimo
    mv = resolver_minmax(μ, [Σnom], nothing; peso_max = cfg.peso_max)
    r_mv = dot(μ, mv.x)
    r_max = retorno_maximo(μ, cfg.peso_max)
    Rbar = cfg.retorno_alvo === :igual ? mean(μ) : Float64(cfg.retorno_alvo)
    if Rbar > r_max
        error("R̄ = $(pct(Rbar)) é maior que o retorno máximo possível ($(pct(r_max))).")
    elseif Rbar < r_mv
        @info "R̄ abaixo do retorno da carteira de variância mínima: a restrição não fica ativa."
    end
    @printf("\nRetorno da carteira de variância mínima: %s | R̄ usado: %s\n",
            pct(r_mv), pct(Rbar))

    # ------------------------------------------------------------ modelos
    println("\n", "="^78, "\n3. Otimização (JuMP + Gurobi)\n", "="^78)
    t1 = @elapsed nom = resolver_minmax(μ, [Σnom], Rbar; peso_max = cfg.peso_max)
    t2 = @elapsed rob = resolver_minmax(μ, Σs, Rbar; peso_max = cfg.peso_max)
    @printf("Tempo de solução: nominal %.1f s | cenários %.1f s\n", t1, t2)
    # compara as duas carteiras na MESMA base (cada uma vence no seu critério)
    vol_em(x, S) = sqrt(dot(x, S * x))
    pior(x) = sqrt(maximum(dot(x, S * x) for S in Σs))
    @printf("Vol. no cenário histórico: Nominal %s | Cenários %s   (critério do nominal)\n",
            pct(vol_em(nom.x, Σnom)), pct(vol_em(rob.x, Σnom)))
    @printf("Vol. no pior cenário:      Nominal %s | Cenários %s   (critério do robusto)\n",
            pct(pior(nom.x)), pct(pior(rob.x)))

    println("\nMesmo problema de cenários por planos de corte (gap a cada iteração):")
    t3 = @elapsed pc = planos_de_corte(μ, nomes, Σs, Rbar; peso_max = cfg.peso_max)
    imprimir_cortes(pc.historico)
    @printf("Tempo: %.1f s | diferença máx. de pesos para a solução direta: %.2e\n",
            t3, maximum(abs.(pc.x .- rob.x)))

    println("\nPesos de pooling λ (Rustem et al., 2000) — soma = ",
            @sprintf("%.4f", sum(rob.λ)))
    for (nm, l) in zip(nomes, rob.λ)
        l > 1e-4 && @printf("  %-14s λ = %.3f  (ativo)\n", nm, l)
    end

    igual = fill(1 / n, n)
    carteiras = ["Nominal" => nom.x, "Cenários" => rob.x, "1/N" => igual]

    println("\nDiversificação e retorno esperado (na amostra):")
    for (nm, x) in carteiras
        k, ef = diversificacao(x)
        @printf("  %-9s ativos com peso > 0,01%%: %4d | nº efetivo: %6.1f | μ'x: %s\n",
                nm, k, ef, pct(dot(μ, x)))
    end
    for (nm, x) in carteiras[1:2]
        ordem = sortperm(x, rev = true)[1:min(8, n)]
        println("  Maiores pesos — $nm: ",
                join([@sprintf("%s %.1f%%", D.tickers[i], 100x[i]) for i in ordem], ", "))
    end

    # ------------------------------------------- risco por cenário (na amostra)
    println("\n", "="^78, "\n4. Volatilidade anual de cada carteira em cada cenário\n", "="^78)
    @printf("%-14s", "cenário");  for (nm, _) in carteiras; @printf("%11s", nm); end; println()
    tabela_risco = DataFrame(cenario = nomes)
    for (nm, x) in carteiras
        tabela_risco[!, nm] = [sqrt(dot(x, Σ * x)) for Σ in Σs]
    end
    for i in eachindex(nomes)
        @printf("%-14s", nomes[i])
        for (nm, _) in carteiras; @printf("%11s", pct(tabela_risco[i, nm])); end
        println()
    end
    @printf("%-14s", "PIOR CASO")
    for (nm, _) in carteiras; @printf("%11s", pct(maximum(tabela_risco[!, nm]))); end
    println()

    # --------------------------------------------- fora da amostra
    println("\n", "="^78, "\n5. Fora da amostra (pesos fixos, rebalanceamento diário)\n", "="^78)
    @printf("%-10s %10s %10s %8s %12s %10s\n", "carteira", "retorno", "vol.", "Sharpe",
            "max. queda", "pior dia")
    linhas = DataFrame(carteira = String[], retorno = Float64[], vol = Float64[],
                       sharpe = Float64[], max_drawdown = Float64[], pior_dia = Float64[])
    series = [(nm => desempenho(x, D.RT, D.rfT)) for (nm, x) in carteiras]
    push!(series, "S&P 500" => desempenho_serie(D.spT, D.rfT))
    for (nm, p) in series
        @printf("%-10s %10s %10s %8.2f %12s %10s\n", nm, pct(p.retorno), pct(p.vol),
                p.sharpe, pct(p.max_drawdown), pct(p.pior_dia))
        push!(linhas, (nm, p.retorno, p.vol, p.sharpe, p.max_drawdown, p.pior_dia))
    end

    # ---------------------------------------------------------- arquivos
    mkpath(cfg.pasta_saida)
    pesos = DataFrame(ticker = D.tickers, nominal = nom.x, cenarios = rob.x, mu_anual = μ)
    pesos = sort(filter(r -> r.nominal > 1e-6 || r.cenarios > 1e-6, pesos), :cenarios, rev = true)
    CSV.write(joinpath(cfg.pasta_saida, "pesos.csv"), pesos)
    CSV.write(joinpath(cfg.pasta_saida, "risco_por_cenario.csv"), tabela_risco)
    CSV.write(joinpath(cfg.pasta_saida, "fora_da_amostra.csv"), linhas)
    gn = ganhos_reais(nom.x, D.RT);  gr = ganhos_reais(rob.x, D.RT)
    g1 = ganhos_reais(igual, D.RT)
    CSV.write(joinpath(cfg.pasta_saida, "evolucao_patrimonio.csv"),
              DataFrame(data = D.datasT, nominal = gn.patrimonio, cenarios = gr.patrimonio,
                        igual = g1.patrimonio, sp500 = 100 .* cumprod(1 .+ D.spT)))
    @printf("\nR\$ 100 comprados em %s e mantidos até %s: Nominal R\$ %.2f | Cenários R\$ %.2f | 1/N R\$ %.2f\n",
            D.datasT[1], D.datasT[end], gn.patrimonio[end], gr.patrimonio[end], g1.patrimonio[end])
    CSV.write(joinpath(cfg.pasta_saida, "iteracoes_planos_de_corte.csv"), pc.historico)
    CSV.write(joinpath(cfg.pasta_saida, "lambda_cenarios.csv"),
              DataFrame(cenario = nomes, lambda = rob.λ))
    println("\nArquivos salvos em ", cfg.pasta_saida)
    return (nominal = nom, cenarios = rob, dados = D, cenarios_cov = cen, Rbar = Rbar)
end

resultado = principal(CONFIG)