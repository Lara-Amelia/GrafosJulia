# =============================================================================
#  exemplo_orcamento.jl — o modelo ORÇAMENTÁRIO nas entradas de Σ (ilustrativo)
#
#  Mostra COMO o modelo de Bertsimas & Sim aplicado entrada a entrada em Σ
#  poderia ser resolvido (planos de corte e dual direto, ambos com o Gurobi em
#  modo não convexo) e, ao mesmo tempo, POR QUE ele não é válido: o adversário
#  escolhe matrizes que não são covariâncias. Ver EXPLICACAO_ORCAMENTO.md.
#
#  Uso:  julia --project=. exemplo_orcamento.jl
# =============================================================================

include("portfolio.jl")
include("orcamento.jl")

const CONFIG_ORC = (
    arquivo          = joinpath(@__DIR__, "spData.csv"),
    tickers          = ["AAPL", "MSFT", "NVDA", "JPM", "BAC", "XOM", "JNJ", "PG", "KO", "NEE"],
    inicio_estimacao = Date(2020, 8, 21),
    fim_estimacao    = Date(2025, 8, 21),
    fim_teste        = Date(2026, 8, 21),
    encolher         = false,     # Σ⁰ = covariância amostral (true: Ledoit–Wolf)
    Γ                = 5,         # orçamento: até Γ das m = 55 entradas no extremo
    T_delta          = 36,        # tamanho de amostra "equivalente" para os desvios δ
    rodar_dual       = true,      # resolver também a forma dual direta (não convexa)
    pasta_saida      = joinpath(@__DIR__, "resultados_orcamento"),
)

pct(v) = @sprintf("%5.1f%%", 100v)
linha(c = '=') = println(c^78)

function exemplo_orcamento(cfg)
    d = carregar_dados(cfg.arquivo)
    D = preparar_janelas(d; inicio_est = cfg.inicio_estimacao, fim_est = cfg.fim_estimacao,
                         fim_teste = cfg.fim_teste, tickers = cfg.tickers)
    tk = D.tickers;  n = length(tk);  m = n * (n + 1) ÷ 2
    μ = vec(mean(D.RE, dims = 1)) .* DIAS_ANO
    Σ0 = estimar_cov(D.RE; encolher = cfg.encolher)
    δ = desvios_orcamento(Σ0; T_delta = cfg.T_delta)
    Γ = cfg.Γ
    Rbar = mean(μ)

    # ------------------------------------------------------------- 1. o conjunto
    linha(); println("1. O conjunto orçamentário"); linha()
    @printf("Ativos: %d | entradas distintas de Σ: m = %d | Γ = %d | vértices: C(%d,%d) = %s\n",
            n, m, Γ, m, Γ, string(binomial(big(m), Γ)))
    @printf("Desvio máximo médio de uma variância: %s do valor estimado (T_delta = %d)\n",
            pct(mean(diag(δ) ./ diag(Σ0))), cfg.T_delta)
    fr = fracao_vertices_invalidos(Σ0, δ, Γ)
    @printf("Vértices que NÃO são covariâncias válidas (amostra de 2.000): %s\n", pct(fr))
    @printf("R̄ = %s (retorno esperado da carteira 1/N)\n", pct(Rbar))

    # ------------------------------------------------------- 2. nominal
    println(); linha(); println("2. Carteira nominal (Markowitz com Σ⁰)"); linha()
    nom = resolver_minmax(μ, [Σ0], Rbar)
    adv_nom = adversario_orcamento(nom.x, Σ0, δ, Γ)
    @printf("Vol. com Σ⁰: %s | vol. no pior caso orçamentário: %s\n",
            pct(sqrt(nom.pior_risco)), pct(sqrt(adv_nom.risco)))

    # ------------------------------------------------------- 3. planos de corte
    println(); linha(); println("3. Forma R3: planos de corte (mestre global + adversário guloso)"); linha()
    t3 = @elapsed pc = planos_de_corte_orcamento(μ, Σ0, δ, Γ, Rbar; tickers = tk)
    @printf("%4s %10s %10s %10s %8s %12s %5s  %s\n", "it.", "LB", "UB", "gap", "gap %",
            "menor autov.", "PSD?", "entradas atacadas")
    for r in eachrow(pc.historico)
        @printf("%4d %10.5f %10.5f %10.5f %7.2f%% %12.4f %5s  %s\n", r.iteracao, r.LB, r.UB,
                r.gap, 100 * r.gap / (r.LB + r.gap), r.menor_autovalor,
                r.psd ? "sim" : "NÃO", r.entradas_atacadas)
    end
    nruins = count(.!pc.historico.psd)
    @printf("%d iterações em %.1f s | %d de %d matrizes geradas pelo adversário não são PSD\n",
            nrow(pc.historico), t3, nruins, nrow(pc.historico))
    @printf("Ótimo robusto: vol. no pior caso %s (nominal: %s)\n",
            pct(sqrt(pc.pior_risco)), pct(sqrt(adv_nom.risco)))

    # ------------------------------------------------------- 4. dual direto
    du = nothing
    if cfg.rodar_dual
        println(); linha(); println("4. Forma R1: dual de Bertsimas–Sim (restrições bilineares x_i x_j)"); linha()
        t4 = @elapsed du = dual_direto_orcamento(μ, Σ0, δ, Γ, Rbar)
        @printf("Status: %s | valor %.5f | limite inferior %.5f | %.1f s\n",
                du.status, du.valor, du.LB, t4)
        @printf("Diferença para os planos de corte: valor %.2e | pesos (máx.) %.2e\n",
                abs(du.valor - pc.pior_risco), maximum(abs.(du.x .- pc.x)))
    end

    # ------------------------------------------------------- 5. pesos
    println(); linha(); println("5. Pesos"); linha()
    @printf("%-6s %10s %12s\n", "ativo", "Nominal", "Orçamento")
    for i in 1:n
        @printf("%-6s %10s %12s\n", tk[i], pct(nom.x[i]), pct(pc.x[i]))
    end

    # ------------------------------------------------------- 6. diagnóstico
    println(); linha(); println("6. As matrizes contra as quais a carteira robusta se protege"); linha()
    # No ótimo, várias matrizes da lista empatam no pior risco (como os cenários
    # ativos do modelo de cenários): todas elas determinam a solução.
    riscos = [dot(pc.x, S * pc.x) for S in pc.lista]
    topo = maximum(riscos)
    ativas = findall(r -> r >= topo - 1e-4 * topo, riscos)
    autov = [eigmin(Symmetric(pc.lista[k])) for k in ativas]
    @printf("%d matrizes empatadas no pior risco (até 0,01%%); %d delas NÃO são PSD:\n",
            length(ativas), count(<(0), autov))
    for (k, λ) in zip(ativas, autov)
        @printf("  matriz %2d  risco %.5f  menor autovalor %8.4f  %s\n", k - 1, riscos[k], λ,
                λ < 0 ? "← não é covariância" : "")
    end
    kruim = ativas[argmin(autov)]
    if minimum(autov) < 0
        Sr = pc.lista[kruim]
        E = eigen(Symmetric(Sr))
        v = E.vectors[:, 1] ./ sum(abs, E.vectors[:, 1])
        println("Exemplo (matriz $(kruim - 1)): esta 'carteira' de compra e venda teria variância negativa:")
        println("  ", join([@sprintf("%s %+.0f%%", tk[i], 100v[i]) for i in 1:n if abs(v[i]) > 0.02], ", "))
        @printf("  'variância' = %.5f\n", dot(v, Sr * v))
        for i in 1:n, j in (i + 1):n
            ρ = Sr[i, j] / sqrt(Sr[i, i] * Sr[j, j])
            abs(ρ) > 1 && @printf("  Correlação implícita %s–%s = %.2f (impossível)\n", tk[i], tk[j], ρ)
        end
    end

    # ------------------------------------------- 6b. contra cenários reais
    println(); linha(); println("6b. Volatilidade em cenários reais (matrizes estimadas dos dados)"); linha()
    cen = gerar_cenarios(D; encolher = cfg.encolher)
    rob_cen = resolver_minmax(μ, last.(cen), Rbar)
    carts = ["Nominal" => nom.x, "Orçamento" => pc.x, "Cenários" => rob_cen.x]
    @printf("%-10s", "cenário");  for (nm, _) in carts; @printf("%11s", nm); end;  println()
    for (nm, S) in cen
        @printf("%-10s", nm);  for (_, x) in carts; @printf("%11s", pct(sqrt(dot(x, S * x)))); end
        println()
    end
    println("(o orçamento protege contra desvios de entradas isoladas, não contra o que")
    println(" acontece numa crise real, em que as correlações sobem todas juntas)")

    # ------------------------------------------------------- 7. Γ = m (caixa)
    println(); linha(); println("7. Caso extremo Γ = m (caixa: todas as entradas no máximo)"); linha()
    if eigmin(Symmetric(δ)) >= 0
        caixa = resolver_minmax(μ, [Σ0 .+ δ], Rbar)
        @printf("δ é PSD ⇒ o pior caso é Σ⁰ + δ e o problema é CONVEXO. Vol. no pior caso: %s\n",
                pct(sqrt(caixa.pior_risco)))
        println("  (a não convexidade é causada pelo orçamento intermediário 0 < Γ < m)")
    else
        println("δ não é PSD: mesmo com Γ = m o problema não é convexo.")
    end

    # ------------------------------------------------------- 8. fora da amostra
    println(); linha(); println("8. Fora da amostra ($(D.datasT[1]) a $(D.datasT[end]))"); linha()
    @printf("%-10s %9s %9s %8s %11s\n", "carteira", "retorno", "vol.", "Sharpe", "máx. queda")
    for (nm, x) in ["Nominal" => nom.x, "Orçamento" => pc.x]
        p = desempenho(x, D.RT, D.rfT)
        @printf("%-10s %9s %9s %8.2f %11s\n", nm, pct(p.retorno), pct(p.vol), p.sharpe, pct(p.max_drawdown))
    end

    mkpath(cfg.pasta_saida)
    CSV.write(joinpath(cfg.pasta_saida, "iteracoes.csv"), pc.historico)
    CSV.write(joinpath(cfg.pasta_saida, "pesos.csv"),
              DataFrame(ticker = tk, nominal = nom.x, orcamento = pc.x))
    println("\nArquivos salvos em ", cfg.pasta_saida)
    return (nominal = nom, orcamento = pc, dual = du)
end

resultado_orcamento = exemplo_orcamento(CONFIG_ORC)