# =============================================================================
#  exemplo_20cenarios.jl — exemplo pequeno (10 ações) com 20 cenários trimestrais
#
#  Mesmas ações, janelas e saídas do exemplo_pequeno.jl, mas o conjunto de
#  incerteza tem 20 matrizes de covariância: uma para cada trimestre da janela
#  de estimação (5 anos × 4 trimestres, ≈ 63 dias úteis cada). Assim os
#  cenários competem entre si e os planos de corte precisam de várias
#  iterações para fechar o gap.
#
#  Modelo nominal:   min x'Σx            (Σ = janela inteira, "histórico")
#  Modelo cenários:  min t  s.a. t ≥ x'Σᵏx, k = 1..20 (um Σᵏ por trimestre)
#  (ambos com μ'x ≥ R̄, 1'x = 1, x ≥ 0)
#
#  Uso:  julia --project=. exemplo_20cenarios.jl
# =============================================================================

include("portfolio.jl")

const CONFIG_20 = (
    arquivo          = joinpath(@__DIR__, "spData.csv"),
    tickers          = ["AAPL", "MSFT", "NVDA", "JPM", "BAC", "XOM", "JNJ", "PG", "KO", "NEE"],
    inicio_estimacao = Date(2020, 8, 21),
    fim_estimacao    = Date(2025, 8, 21),
    fim_teste        = Date(2026, 8, 21),
    meses_por_janela = 3,                   # 3 = trimestres → 20 cenários em 5 anos
    min_obs          = 30,                  # janelas com menos dias são descartadas (> nº de ativos)
    retorno_alvo     = :igual,              # R̄ = retorno esperado da carteira 1/N
    encolher         = false,               # true: Ledoit–Wolf; false: covariância amostral pura
    pasta_saida      = joinpath(@__DIR__, "resultados_20cenarios"),
)

pct(v) = @sprintf("%5.1f%%", 100v)
linha(c = '=') = println(c^78)

"""
    cenarios_por_janela(D, inicio, fim; meses = 3, min_obs = 30, encolher = false)

Divide a janela de estimação em blocos consecutivos de `meses` meses e estima
uma matriz de covariância COMPLETA (anualizada) em cada bloco. Com 10 ativos e
≈ 63 dias por trimestre, toda matriz é definida positiva.
"""
function cenarios_por_janela(D, inicio::Date, fim::Date; meses = 3, min_obs = 30,
                             encolher = false)
    cen = Pair{String,Matrix{Float64}}[]
    obs = Int[]
    a = inicio
    while a < fim
        b = min(a + Month(meses), fim)
        sel = (D.datasE .> a) .& (D.datasE .<= b)
        a == inicio && (sel .|= D.datasE .== a)
        if count(sel) >= min_obs
            push!(cen, "tri " * Dates.format(a, "yyyy-mm") => estimar_cov(D.RE[sel, :]; encolher))
            push!(obs, count(sel))
        end
        a = b
    end
    return cen, obs
end

"Tabela de planos de corte para muitos cenários: mostra quantos estão no mestre e qual entrou."
function imprimir_cortes_curto(hist)
    @printf("%4s %8s %10s %10s %10s %8s  %-14s %s\n", "it.", "nº mestre", "LB", "UB",
            "gap", "gap %", "pior cenário", "último a entrar")
    for r in eachrow(hist)
        no_mestre = split(r.cenarios_no_mestre, ", ")
        @printf("%4d %8d %10.5f %10.5f %10.5f %7.2f%%  %-14s %s\n", r.iteracao,
                length(no_mestre), r.LB, r.UB, r.gap, 100 * r.gap / (r.LB + r.gap),
                r.pior_cenario, no_mestre[end])
    end
end

function exemplo20(cfg)
    d = carregar_dados(cfg.arquivo)
    D = preparar_janelas(d; inicio_est = cfg.inicio_estimacao, fim_est = cfg.fim_estimacao,
                         fim_teste = cfg.fim_teste, tickers = cfg.tickers)
    tk = D.tickers;  n = length(tk)
    μ = vec(mean(D.RE, dims = 1)) .* DIAS_ANO
    Σ = estimar_cov(D.RE; encolher = cfg.encolher)          # janela inteira (nominal)
    vol = sqrt.(diag(Σ))

    # --------------------------------------------------------------- dados
    linha(); println("1. Os 10 ativos (estimação: $(D.datasE[1]) a $(D.datasE[end]))"); linha()
    @printf("%-6s %8s %8s\n", "ativo", "μ (a.a.)", "vol.")
    for i in 1:n
        @printf("%-6s %8s %8s\n", tk[i], pct(μ[i]), pct(vol[i]))
    end
    println("\nCorrelações (janela inteira):")
    ρ = Σ ./ (vol * vol')
    @printf("%6s", "");  for j in 1:n; @printf("%6s", tk[j]); end;  println()
    for i in 1:n
        @printf("%6s", tk[i]);  for j in 1:n; @printf("%6.2f", ρ[i, j]); end;  println()
    end

    # ------------------------------------------------------------ cenários
    cen, obs = cenarios_por_janela(D, cfg.inicio_estimacao, cfg.fim_estimacao;
                                   meses = cfg.meses_por_janela, min_obs = cfg.min_obs,
                                   encolher = cfg.encolher)
    nomes = first.(cen);  Σs = last.(cen);  K = length(cen)
    println(); linha()
    println("2. $K cenários: uma matriz por janela de $(cfg.meses_por_janela) meses (",
            cfg.encolher ? "com Ledoit–Wolf)" : "covariância amostral, sem correção)"); linha()
    @printf("%-12s %6s %11s %16s\n", "cenário", "dias", "vol. média", "menor autovalor")
    for k in 1:K
        @printf("%-12s %6d %11s %16.2e\n", nomes[k], obs[k], pct(mean(sqrt.(diag(Σs[k])))),
                eigmin(Symmetric(Σs[k])))
    end
    @printf("%-12s %6d %11s %16.2e   (referência do nominal; não entra no conjunto)\n",
            "histórico", size(D.RE, 1), pct(mean(vol)), eigmin(Symmetric(Σ)))

    # --------------------------------------------------------- R̄ e modelos
    mv = resolver_minmax(μ, [Σ], nothing)
    Rbar = cfg.retorno_alvo === :igual ? mean(μ) : Float64(cfg.retorno_alvo)
    @printf("\nVariância mínima: retorno %s, vol. %s | R̄ = %s\n",
            pct(dot(μ, mv.x)), pct(sqrt(mv.pior_risco)), pct(Rbar))

    println(); linha(); println("3. Solução direta (as $K restrições de uma vez)"); linha()
    t0 = time()
    nom = resolver_minmax(μ, [Σ], Rbar)               # Markowitz nominal
    rob = resolver_minmax(μ, Σs, Rbar)                # cenários, formulação direta
    @printf("(tempo: %.2f s)\n", time() - t0)
    @printf("%-6s %10s %10s\n", "ativo", "Nominal", "Cenários")
    for i in 1:n
        @printf("%-6s %10s %10s\n", tk[i], pct(nom.x[i]), pct(rob.x[i]))
    end
    vol_em(x, S) = sqrt(dot(x, S * x))
    pior(x) = sqrt(maximum(dot(x, S * x) for S in Σs))
    @printf("Função objetivo: nominal %.5f (vol. %s) | cenários %.5f (vol. %s)\n",
            nom.pior_risco, pct(sqrt(nom.pior_risco)), rob.pior_risco, pct(sqrt(rob.pior_risco)))
    @printf("Vol. no cenário histórico: Nominal %s | Cenários %s   (critério do nominal)\n",
            pct(vol_em(nom.x, Σ)), pct(vol_em(rob.x, Σ)))
    @printf("Vol. no pior trimestre:    Nominal %s | Cenários %s   (critério do robusto)\n",
            pct(pior(nom.x)), pct(pior(rob.x)))
    ativos_λ = [k for k in 1:K if rob.λ[k] > 1e-4]
    println("Pesos λ dos cenários (soma ", @sprintf("%.3f", sum(rob.λ)), "; ",
            length(ativos_λ), " de $K ativos):  ",
            join([@sprintf("%s %.3f", nomes[k], rob.λ[k]) for k in ativos_λ], ", "))

    # ------------------------------------------------------- planos de corte
    println(); linha(); println("4. Mesma solução por planos de corte (geração de cenários)"); linha()
    println("Mestre começa só com o primeiro trimestre; a cada iteração o oráculo varre os $K")
    println("cenários e o pior entra no mestre. LB = valor do mestre, UB = pior risco real.\n")
    t0 = time()
    pc = planos_de_corte(μ, nomes, Σs, Rbar)
    tempo_pc = time() - t0
    imprimir_cortes_curto(pc.historico)
    @printf("(tempo: %.2f s; %d de %d cenários usados no mestre)\n", tempo_pc,
            length(split(pc.historico.cenarios_no_mestre[end], ", ")), K)
    println("Cenários no mestre final: ", pc.historico.cenarios_no_mestre[end])
    @printf("Solução direta: %.5f | planos de corte: %.5f | diferença máx. de pesos %.2e\n",
            rob.pior_risco, pc.pior_risco, maximum(abs.(pc.x .- rob.x)))

    # ------------------------------------------------------ risco por cenário
    println(); linha(); println("5. Volatilidade anual de cada carteira em cada cenário"); linha()
    carteiras = ["Nominal" => nom.x, "Cenários" => rob.x, "1/N" => fill(1 / n, n)]
    @printf("%-12s", "cenário");  for (nm, _) in carteiras; @printf("%10s", nm); end
    @printf("%8s\n", "λ")
    for k in 1:K
        @printf("%-12s", nomes[k])
        for (_, x) in carteiras; @printf("%10s", pct(vol_em(x, Σs[k]))); end
        @printf("%8s\n", rob.λ[k] > 1e-4 ? @sprintf("%.3f", rob.λ[k]) : "")
    end
    @printf("%-12s", "histórico*");  for (_, x) in carteiras; @printf("%10s", pct(vol_em(x, Σ))); end
    println()
    @printf("%-12s", "PIOR CASO");  for (_, x) in carteiras; @printf("%10s", pct(pior(x))); end
    println()
    vitorias = count(k -> vol_em(rob.x, Σs[k]) < vol_em(nom.x, Σs[k]), 1:K)
    println("* janela inteira, fora do conjunto de incerteza.")
    println("Cenários em que a carteira robusta tem vol. menor que a nominal: $vitorias de $K")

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
    CSV.write(joinpath(cfg.pasta_saida, "risco_por_cenario.csv"),
              DataFrame(cenario = nomes, dias = obs,
                        vol_nominal = [vol_em(nom.x, S) for S in Σs],
                        vol_cenarios = [vol_em(rob.x, S) for S in Σs],
                        vol_igual = [vol_em(fill(1 / n, n), S) for S in Σs],
                        lambda = rob.λ))
    CSV.write(joinpath(cfg.pasta_saida, "iteracoes_planos_de_corte.csv"), pc.historico)
    println("\nArquivos salvos em ", cfg.pasta_saida)
    return (nominal = nom, cenarios = rob, planos_de_corte = pc)
end

resultado_20 = exemplo20(CONFIG_20)