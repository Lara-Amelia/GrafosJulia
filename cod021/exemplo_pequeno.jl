# =============================================================================
#  exemplo_pequeno.jl — exemplo ilustrativo com 10 ações escolhidas à mão
#
#  Mesmo procedimento do main.jl, mas com poucos ativos para que dê para ler
#  tudo na tela: μ, volatilidades, correlações, pesos, risco por cenário e as
#  iterações do método de planos de corte (geração de cenários).
#
#  Uso:  julia --project=. exemplo_pequeno.jl
# =============================================================================

include("portfolio.jl")

const CONFIG_PEQUENO = (
    arquivo          = joinpath(@__DIR__, "spData.csv"),
    # tecnologia (3), bancos (2, muito correlacionados), energia, saúde,
    # consumo básico (2) e energia elétrica
    tickers          = ["AAPL", "MSFT", "NVDA", "JPM", "BAC", "XOM", "JNJ", "PG", "KO", "NEE"],
    inicio_estimacao = Date(2020, 8, 21),
    fim_estimacao    = Date(2025, 8, 21),
    fim_teste        = Date(2026, 8, 21),
    retorno_alvo     = :igual,              # R̄ = retorno esperado da carteira 1/N
    # cenários de estresse por setor (seção 4, conjunto B)
    setores          = ["tecnologia" => ["AAPL", "MSFT", "NVDA"], "bancos" => ["JPM", "BAC"],
                        "petróleo" => ["XOM"], "saúde" => ["JNJ"], "consumo" => ["PG", "KO"],
                        "energia el." => ["NEE"]],
    fator_estresse   = 1.5,
    encolher         = false,               # true: Ledoit–Wolf; false: covariância amostral pura
    pasta_saida      = joinpath(@__DIR__, "resultados_pequeno"),
)

pct(v) = @sprintf("%5.1f%%", 100v)
linha(c = '=') = println(c^78)

function exemplo(cfg)
    d = carregar_dados(cfg.arquivo)
    D = preparar_janelas(d; inicio_est = cfg.inicio_estimacao, fim_est = cfg.fim_estimacao,
                         fim_teste = cfg.fim_teste, tickers = cfg.tickers)
    tk = D.tickers;  n = length(tk)
    μ = vec(mean(D.RE, dims = 1)) .* DIAS_ANO

    # --------------------------------------------------------------- dados
    linha(); println("1. Os 10 ativos (estimação: $(D.datasE[1]) a $(D.datasE[end]))"); linha()
    cen = gerar_cenarios(D; encolher = cfg.encolher)   # histórico, crise, calmaria, anos
    nomes = first.(cen);  Σs = last.(cen);  Σ = Σs[1]
    vol = sqrt.(diag(Σ))
    @printf("%-6s %8s %8s\n", "ativo", "μ (a.a.)", "vol.")
    for i in 1:n
        @printf("%-6s %8s %8s\n", tk[i], pct(μ[i]), pct(vol[i]))
    end
    println("\nCorrelações (cenário histórico):")
    ρ = Σ ./ (vol * vol')
    @printf("%6s", "");  for j in 1:n; @printf("%6s", tk[j]); end;  println()
    for i in 1:n
        @printf("%6s", tk[i]);  for j in 1:n; @printf("%6.2f", ρ[i, j]); end;  println()
    end

    # ------------------------------------------------------------ cenários
    println(); linha()
    println("2. Cenários (matrizes completas, ",
            cfg.encolher ? "com Ledoit–Wolf)" : "covariância amostral, sem correção)"); linha()
    for (nm, S) in cen
        @printf("%-10s vol. média %s | menor autovalor %.2e\n",
                nm, pct(mean(sqrt.(diag(S)))), eigmin(Symmetric(S)))
    end

    # --------------------------------------------------------- R̄ e modelos
    mv = resolver_minmax(μ, [Σ], nothing)
    Rbar = cfg.retorno_alvo === :igual ? mean(μ) : Float64(cfg.retorno_alvo)
    @printf("\nVariância mínima: retorno %s, vol. %s | R̄ = %s\n",
            pct(dot(μ, mv.x)), pct(sqrt(mv.pior_risco)), pct(Rbar))

    println(); linha(); println("3. Solução direta (todas as restrições de uma vez)"); linha()
    nom = resolver_minmax(μ, [Σ], Rbar)               # Markowitz nominal
    rob = resolver_minmax(μ, Σs, Rbar)                # cenários, formulação direta
    @printf("%-6s %10s %10s\n", "ativo", "Nominal", "Cenários")
    for i in 1:n
        @printf("%-6s %10s %10s\n", tk[i], pct(nom.x[i]), pct(rob.x[i]))
    end
    # compara as duas carteiras na MESMA base (cada uma vence no seu critério)
    vol_em(x, S) = sqrt(dot(x, S * x))
    pior(x) = sqrt(maximum(dot(x, S * x) for S in Σs))
    @printf("Vol. no cenário histórico: Nominal %s | Cenários %s   (critério do nominal)\n",
            pct(vol_em(nom.x, Σ)), pct(vol_em(rob.x, Σ)))
    @printf("Vol. no pior cenário:      Nominal %s | Cenários %s   (critério do robusto)\n",
            pct(pior(nom.x)), pct(pior(rob.x)))
    println("Pesos λ dos cenários (soma ", @sprintf("%.3f", sum(rob.λ)), "):  ",
            join([@sprintf("%s %.3f", nomes[k], rob.λ[k]) for k in eachindex(nomes) if rob.λ[k] > 1e-4], ", "))

    # ------------------------------------------------------- planos de corte
    println(); linha(); println("4. Mesma solução por planos de corte (geração de cenários)"); linha()
    pc = planos_de_corte(μ, nomes, Σs, Rbar)
    println("Conjunto A — cenários estimados dos dados:")
    imprimir_cortes(pc.historico)
    @printf("Diferença máxima de pesos entre planos de corte e solução direta: %.2e\n",
            maximum(abs.(pc.x .- rob.x)))
    println("(a crise domina os outros cenários: o gap fecha assim que ela entra no mestre)")

    # Conjunto B: cenários que competem (estresse de cada setor), para ver o gap fechar aos poucos
    println("\nConjunto B — estresse por setor (volatilidades do setor × $(cfg.fator_estresse)):")
    cenB = cenarios_estresse(Σ, tk, cfg.setores; fator = cfg.fator_estresse)
    nomesB = first.(cenB);  ΣsB = last.(cenB)
    pcB = planos_de_corte(μ, nomesB, ΣsB, Rbar)
    imprimir_cortes(pcB.historico)
    robB = resolver_minmax(μ, ΣsB, Rbar)
    @printf("Solução direta: %.5f | planos de corte: %.5f | diferença máx. de pesos %.2e\n",
            robB.pior_risco, pcB.pior_risco, maximum(abs.(pcB.x .- robB.x)))
    println("Pesos λ no ótimo: ",
            join([@sprintf("%s %.3f", nomesB[k], robB.λ[k]) for k in eachindex(nomesB) if robB.λ[k] > 1e-4], ", "))
    println("Carteira: ", join([@sprintf("%s %.1f%%", tk[i], 100robB.x[i]) for i in 1:n if robB.x[i] > 1e-4], ", "))

    # ------------------------------------------------------ risco por cenário
    println(); linha(); println("5. Volatilidade anual de cada carteira em cada cenário"); linha()
    carteiras = ["Nominal" => nom.x, "Cenários" => rob.x, "1/N" => fill(1 / n, n)]
    @printf("%-10s", "cenário");  for (nm, _) in carteiras; @printf("%10s", nm); end;  println()
    for (nm, S) in cen
        @printf("%-10s", nm);  for (_, x) in carteiras; @printf("%10s", pct(sqrt(dot(x, S * x)))); end
        println()
    end
    @printf("%-10s", "PIOR CASO")
    for (_, x) in carteiras; @printf("%10s", pct(sqrt(maximum(dot(x, S * x) for S in Σs)))); end
    println()

    # ------------------------------------------------------- fora da amostra
    println(); linha(); println("6. Fora da amostra ($(D.datasT[1]) a $(D.datasT[end]))"); linha()
    @printf("%-10s %9s %9s %8s %11s\n", "carteira", "retorno", "vol.", "Sharpe", "máx. queda")
    res = [(nm => desempenho(x, D.RT, D.rfT)) for (nm, x) in carteiras]
    push!(res, "S&P 500" => desempenho_serie(D.spT, D.rfT))
    for (nm, p) in res
        @printf("%-10s %9s %9s %8.2f %11s\n", nm, pct(p.retorno), pct(p.vol), p.sharpe,
                pct(p.max_drawdown))
    end

    # ------------------------------------------------------- ganhos efetivos
    println(); linha(); println("7. Ganhos efetivos: R\$ 100 investidos em $(D.datasT[1]), sem rebalancear"); linha()
    gn = ganhos_reais(nom.x, D.RT);  gr = ganhos_reais(rob.x, D.RT)
    g1 = ganhos_reais(fill(1 / n, n), D.RT)
    @printf("%-6s %10s | %8s %10s | %8s %10s\n", "ativo", "rendeu",
            "peso nom", "ganho R\$", "peso cen", "ganho R\$")
    for i in sortperm(gr.contribuicao .+ gn.contribuicao, rev = true)
        @printf("%-6s %10s | %8s %10.2f | %8s %10.2f\n", tk[i], pct(gn.retorno_ativo[i]),
                pct(nom.x[i]), 100gn.contribuicao[i], pct(rob.x[i]), 100gr.contribuicao[i])
    end
    @printf("%-6s %10s | %8s %10.2f | %8s %10.2f\n", "TOTAL", "", "100%",
            100gn.total, "100%", 100gr.total)
    sp_pat = 100 .* cumprod(1 .+ D.spT)
    @printf("Valor final: Nominal R\$ %.2f | Cenários R\$ %.2f | 1/N R\$ %.2f | S&P 500 R\$ %.2f\n",
            gn.patrimonio[end], gr.patrimonio[end], g1.patrimonio[end], sp_pat[end])

    println("\nEvolução do patrimônio (último dia útil de cada mês):")
    @printf("%-12s %10s %10s %10s %10s\n", "data", "Nominal", "Cenários", "1/N", "S&P 500")
    meses = yearmonth.(D.datasT)
    for ym in unique(meses)
        t = findlast(==(ym), meses)
        @printf("%-12s %10.2f %10.2f %10.2f %10.2f\n", string(D.datasT[t]),
                gn.patrimonio[t], gr.patrimonio[t], g1.patrimonio[t], sp_pat[t])
    end

    # --------------------------------------------------------------- arquivos
    mkpath(cfg.pasta_saida)
    CSV.write(joinpath(cfg.pasta_saida, "evolucao_patrimonio.csv"),
              DataFrame(data = D.datasT, nominal = gn.patrimonio, cenarios = gr.patrimonio,
                        igual = g1.patrimonio, sp500 = sp_pat))
    CSV.write(joinpath(cfg.pasta_saida, "ganhos_por_ativo.csv"),
              DataFrame(ticker = tk, retorno_periodo = gn.retorno_ativo,
                        peso_nominal = nom.x, ganho_nominal = gn.contribuicao,
                        peso_cenarios = rob.x, ganho_cenarios = gr.contribuicao))
    CSV.write(joinpath(cfg.pasta_saida, "pesos.csv"),
              DataFrame(ticker = tk, mu_anual = μ, vol_anual = vol,
                        nominal = nom.x, cenarios = rob.x, planos_de_corte = pc.x))
    CSV.write(joinpath(cfg.pasta_saida, "iteracoes_planos_de_corte.csv"), pc.historico)
    CSV.write(joinpath(cfg.pasta_saida, "iteracoes_planos_de_corte_estresse.csv"), pcB.historico)
    println("\nArquivos salvos em ", cfg.pasta_saida)
    return (nominal = nom, cenarios = rob, planos_de_corte = pc)
end

resultado_pequeno = exemplo(CONFIG_PEQUENO)