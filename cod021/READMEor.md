# O modelo orçamentário nas entradas de Σ: como poderia ser resolvido e por que não é válido

Arquivos: `orcamento.jl` (funções) e `exemplo_orcamento.jl` (exemplo com as mesmas 10 ações
do `exemplo_pequeno.jl`). Para rodar: `julia --project=. exemplo_orcamento.jl`.

> **Aviso.** Este código é ilustrativo. Ele resolve corretamente o problema de otimização,
> mas o problema em si não é um modelo válido de incerteza para covariâncias. O objetivo é
> mostrar, com os dados reais, as quatro falhas discutidas no relatório.

## 1. O modelo

Cada entrada distinta da matriz de covariância (i ≤ j; são m = n(n+1)/2 = 55 para 10 ações)
pode se desviar do valor estimado:

    σ_ij = σ⁰_ij + δ_ij · z_ij,   |z_ij| ≤ 1,   Σ |z_ij| ≤ Γ,   σ_ji = σ_ij

- **σ⁰:** a covariância estimada (a mesma do Markowitz nominal);
- **δ_ij:** o desvio máximo da entrada, igual a dois desvios-padrão do estimador amostral,
  2·√((σ_ii σ_jj + σ_ij²)/T_delta);
- **Γ:** o orçamento; no máximo Γ entradas vão ao extremo ao mesmo tempo (padrão: Γ = 5);
- **um único orçamento** para o triângulo superior inteiro. Não pode ser um orçamento "por
  linha", como no original de Bertsimas & Sim, porque cada σ_ij está em duas linhas e a
  matriz perderia a simetria.

A carteira robusta resolve

    min_x  max_{Σ ∈ U(Γ)}  x'Σx    s.a.  μ'x ≥ R̄,  1'x = 1,  x ≥ 0.

**Sobre `T_delta = 36`.** Com os 1.254 dias da janela, os desvios seriam tão pequenos (cerca
de 8% de cada variância) que nenhum vértice deixa de ser PSD: o problema do modelo nem
aparece. `T_delta = 36` corresponde a 3 anos de dados mensais, como na instância do
relatório, e dá desvios de cerca de 47%, mais próximos da incerteza real de uma estimativa
de covariância (que muda com o tempo). Dá para mudar em `CONFIG_ORC`.

## 2. Como ele poderia ser resolvido (o que o código faz)

**Adversário guloso (exato).** Para uma carteira fixa x, o pior caso é um problema linear em
z: cada entrada causa um "dano" c_ij = κ_ij · δ_ij · |x_i x_j| (κ = 2 fora da diagonal, porque
σ_ij aparece duas vezes em x'Σx), e o adversário escolhe as Γ entradas de maior dano. Isso é
`adversario_orcamento`.

**Forma R3 — planos de corte** (`planos_de_corte_orcamento`). Como o conjunto tem C(55, 5),
cerca de 3,5 milhões de vértices, não dá para escrever uma restrição para cada um.

1. O **mestre** resolve o modelo de cenários só com as matrizes já geradas (começa com σ⁰) e
   dá um limite inferior.
2. O **adversário** encontra a pior matriz para a carteira do mestre e dá um limite superior.
3. Se os limites se encontram, para; senão, a matriz nova entra no mestre.

Como as matrizes geradas podem ser **indefinidas**, as restrições t ≥ x'Σᵏx do mestre podem
ser não convexas. Por isso o mestre usa o Gurobi com `NonConvex = 2`, que resolve de forma
global por branch-and-bound espacial. É mais lento e, em geral, só viável para poucos ativos.

**Forma R1 — dual direto** (`dual_direto_orcamento`). É a contraparte robusta obtida pela
dualidade de Bertsimas & Sim:

    min  x'Σ⁰x + Γ q + Σ p_ij
    s.a. p_ij + q ≥ κ_ij δ_ij x_i x_j      ← bilinear (não convexa)
         μ'x ≥ R̄,  1'x = 1,  x ≥ 0,  p, q ≥ 0

No original, o lado direito seria δ_j |x_j|, linear, e o problema seria um LP. Aqui é o
produto x_i x_j. O Gurobi resolve globalmente com `NonConvex = 2`, e o resultado deve
coincidir com o dos planos de corte.

**Forma R6 — caso Γ = m (caixa).** Com todas as entradas no máximo, o pior caso é σ⁰ + δ.
Se δ for PSD (é o caso aqui), o problema volta a ser convexo e é resolvido pela função
comum `resolver_minmax`. Isso mostra que a não convexidade vem do orçamento intermediário.

**Não implementadas:** a forma R4 (impor Σ ⪰ 0, que dá um SDP; o Gurobi não resolve SDPs,
seria preciso MOSEK, SCS ou Clarabel) e a R5 (relaxação de Shor, também um SDP).

## 3. Por que não é válido: o que a saída mostra

| Falha | Onde aparece na saída |
|---|---|
| 1. Não convexidade | o mestre e o dual precisam do modo `NonConvex = 2`; com matrizes PSD não precisariam |
| 2. Matrizes impossíveis | seção 1 (fração de vértices não PSD), seção 3 (coluna "PSD?") e seção 6 |
| 3. Impor PSD tiraria o sentido de Γ | não implementado (exigiria SDP); ver relatório |
| 4. Independência | o δ_ij trata cada entrada como se errasse sozinha; os erros reais são correlacionados |

A **seção 6** é a mais direta: ela pega a matriz contra a qual a carteira robusta se protege
e mostra que ela tem autovalor negativo, exibindo uma "carteira" de compra e venda com
variância negativa e as correlações implícitas maiores que 1.

## 4. Números de referência

Calculados com uma réplica em Python (`encolher = false`, Γ = 5, T_delta = 36). Lá, o mestre
foi resolvido localmente, com várias partidas; o Gurobi, que resolve globalmente, deve dar
resultados muito próximos, mas o número de iterações pode variar um pouco.

- 76% dos vértices sorteados **não são** covariâncias válidas.
- Nominal: volatilidade de 14,1% com σ⁰, e de **17,0%** no pior caso orçamentário.
- Planos de corte: **15 iterações**; **9 das 15** matrizes geradas pelo adversário não são PSD.
  O ótimo robusto tem volatilidade de **16,3%** no pior caso.
- Pesos (%):

| | MSFT | NVDA | JPM | XOM | JNJ | PG | KO |
|---|---|---|---|---|---|---|---|
| Nominal | 0,9 | 12,5 | 10,0 | 15,9 | 23,4 | 12,1 | 25,2 |
| Orçamento | 10,9 | 9,3 | 13,0 | 16,3 | 20,3 | 9,3 | 20,8 |

- A pior matriz da carteira robusta tem menor autovalor −0,022. A "carteira"
  MSFT −28%, NVDA +19%, JPM −16%, BAC +10%, KO −8%, JNJ +7%, PG +6%, XOM −4% teria
  variância de −0,0037, o que é impossível. A correlação implícita entre MSFT e NVDA é 1,04.
- Caixa (Γ = m): δ é PSD, o problema é convexo, e a volatilidade no pior caso é 20,2%.
- Fora da amostra: nominal com retorno de 36,0% e volatilidade de 10,0%; orçamento com 32,9%
  e 9,3%.

## 5. Leitura

O modelo **pode** ser resolvido: os planos de corte e o dual direto chegam ao mesmo ótimo, e
o adversário guloso é exato e barato. O problema não é computacional. É que **a maior parte
das matrizes contra as quais a carteira se protege não são covariâncias de mercado nenhum**,
inclusive a que determina a solução ótima. A carteira robusta acaba diversificando de um
jeito razoável (menos concentrada que a nominal), mas pelo motivo errado: ela se defende de
correlações acima de 1 e de "variâncias negativas", e não de cenários plausíveis.

A alternativa válida, para manter a ideia de orçamento, é aplicá-lo a **direções que
preservam a estrutura** da matriz, como fatores ou autovalores (seção 2e do relatório).
Para incerteza baseada em dados, o modelo de **cenários** (`exemplo_pequeno.jl`) é válido,
convexo e exato.