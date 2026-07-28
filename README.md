# Outlook de Política Monetária — Zona do Euro (2026/2027)

Diagnóstico estagflacionário e cenários de política monetária para a Zona do Euro, construídos a partir de um modelo Novo-Keynesiano (NK) estimado em **Dynare**, com apoio de tratamento de dados em **R**.

Trabalho da disciplina *Teoria e Prática da Política Monetária* — FGV/EESP (Junho de 2026).

## Contexto

Após a convergência da inflação à meta de 2,0% (2023–2025), a Zona do Euro sofreu um choque exógeno de oferta em 2026 (disrupção no Estreito de Ormuz, com o Brent chegando a US$ 113/barril). O projeto usa um modelo NK mínimo (curva IS, Curva de Phillips Novo-Keynesiana e Regra de Taylor) para:

- Identificar a natureza do choque (oferta vs. demanda) via IRFs e decomposição histórica;
- Estimar o juro neutro (r*) e o hiato do produto (filtros HLW/Kalman e HP);
- Projetar um **cenário base** (choque transitório, convergência a 2,0% em 2027) e um **cenário alternativo** (persistência do choque, desancoragem e aperto monetário mais severo, com variantes "branda" e "forte");
- Discutir o dilema do BCE diante de uma Curva de Phillips achatada e o risco de desancoragem das expectativas (evidenciado pelo salto do CES de 2,5% para 4,0%).

## Estrutura do repositório

```
.
├── Dados_Excel.R                  # tratamento e montagem da base trimestral (HICP, núcleo, produto, r*)
├── Dados/
│   ├── HICP.csv                   # inflação cheia (HICP)
│   ├── COREH.csv                  # inflação de núcleo
│   ├── OUT.csv                    # produto / PIB
│   ├── DFR.csv                    # taxa de depósito do BCE
│   ├── observables.csv            # série final demediada (pi, i, x) usada no Dynare
│   ├── dados_trimestrais_nk.csv   # base trimestral consolidada
│   ├── base_trimestral.xlsx / base_final_trimestral.xlsx
│   └── dados_nk_euro_R.xlsx
├── DynareOctave/
│   ├── ue_nk_bayesiano.mod                 # modelo NK com estimação bayesiana (MCMC)
│   ├── ue_nk_forecast.mod                  # modelo calibrado + forecast (cenário base)
│   ├── ue_nk_choque_demanda.mod            # simulação de choque de demanda
│   ├── ue_nk_choque_produtividade.mod      # simulação de choque de produtividade/oferta
│   ├── cen1_tensao_inicial.mod             # cenário alternativo — variante branda
│   ├── cen2_escalada_persistente.mod       # cenário alternativo — variante forte
│   ├── plot_cen1.m / plot_cen2.m           # pós-processamento e gráficos dos cenários
│   ├── pos_processamento_choque_monetario.m
│   ├── pos_processamento_demanda.m
│   ├── pos_processamento_produtividade.m
│   └── observables.csv
├── modelo_nk_ue.xlsx
├── Outlook_Zona_do_Euro.pdf / .pptx        # apresentação final (slides)
└── README.md
```

## O modelo

Modelo NK linearizado (em desvios do estado estacionário):

- **IS:** `x_t = E_t[x_{t+1}] − (1/σ)(i_t − E_t[π_{t+1}] − r*) + e_x`
- **NKPC:** `π_t = β·E_t[π_{t+1}] + κ·x_t + e_π`
- **Regra de Taylor (com smoothing):** `i_t = ρ_i·i_{t-1} + (1−ρ_i)(r* + φ_π·π_t + φ_x·x_t) + e_i`

O `r*` é fixado a partir da literatura (Holston-Laubach-Williams), e os demais parâmetros (σ, κ, φ_π, φ_x, ρ_i) são estimados via **inferência bayesiana** (MCMC, `mode_compute=6`, priors baseados em Smets & Wouters 2003) no arquivo `ue_nk_bayesiano.mod`.

## Como reproduzir

**Pré-requisitos:** Dynare (MATLAB ou Octave) e R (pacotes `readr`, `mFilter`, `lubridate`, `tidyverse`, `dlm`, `seasonal`).

1. Rodar `Dados_Excel.R` para gerar/atualizar as séries tratadas em `Dados/` (ajustar os caminhos de leitura dos CSVs para o seu ambiente).
2. Na pasta `DynareOctave/`, no MATLAB/Octave:
   ```
   cd DynareOctave
   dynare ue_nk_bayesiano        % estimação bayesiana e forecast do cenário base
   dynare ue_nk_choque_demanda   % IRFs de choque de demanda
   dynare ue_nk_choque_produtividade  % IRFs de choque de produtividade/oferta
   dynare cen1_tensao_inicial    % cenário alternativo, variante branda
   plot_cen1
   dynare cen2_escalada_persistente  % cenário alternativo, variante forte
   plot_cen2
   ```
3. Os gráficos e a tabela de parâmetros posteriores (`posterior_parametros.csv`) são exportados automaticamente durante a execução.

## Principais conclusões

- O episódio de 2026 é consistente com um **choque de oferta estagflacionário** (hiato próximo de zero, energia puxando a inflação cheia), não um superaquecimento de demanda.
- A **Curva de Phillips achatada** na Zona do Euro torna a desinflação via juros custosa em termos de atividade (ratio de sacrifício elevado).
- O salto da expectativa de inflação dos consumidores (CES) de 2,5% para 4,0% indica risco de desancoragem, compatível com a variante "forte" do cenário alternativo.
- A alta preventiva do BCE (DFR a 2,25% em jun/2026) é entendida como medida para preservar a âncora de 2,0% e evitar um custo de desinflação maior no futuro.
- O desfecho para 2027 depende principalmente da persistência do choque energético (trajetória do Brent) e da contenção de efeitos de segunda ordem sobre salários.

## Autores

Kevin Lima Luisa Spessotto — FGV/EESP
