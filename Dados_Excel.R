# ============================================================
# MODELO HLW PARA A ZONA DO EURO - VERSÃO CORRIGIDA
# Kevin - FGV/EESP - Política Monetária
# ============================================================

library(readr)
library(mFilter)
library(lubridate)
library(tidyverse)
library(dlm)
library(seasonal)   # X-13-ARIMA-SEATS para dessazonalização

# ------------------------------------------------------------
# 1. LEITURA E PREPARAÇÃO DOS DADOS
# ------------------------------------------------------------

HICP <- read_delim("C:/Users/KEVIN/Desktop/Lições FGV/8 Semestre/Monetaria/Dados/HICP.csv", 
                   delim = ";", escape_double = FALSE, trim_ws = TRUE)
HICP <- HICP[-1, ]
colnames(HICP)[1] <- "DATA"
colnames(HICP)[2] <- "HICP"

COREH <- read_csv("C:/Users/KEVIN/Desktop/Lições FGV/8 Semestre/Monetaria/Dados/COREH.csv")
COREH <- COREH[-1, -2]
colnames(COREH)[1] <- "DATA"
colnames(COREH)[2] <- "COREH"
COREH$DATA <- format(as.Date(COREH$DATA), "%Y-%m")

INFLA <- merge(COREH, HICP, by = "DATA", all = FALSE)
INFLA$DATA <- as.Date(paste0(INFLA$DATA, "-01"))

OUT <- read_csv("C:/Users/KEVIN/Desktop/Lições FGV/8 Semestre/Monetaria/Dados/OUT.csv")
colnames(OUT)[1] <- "DATA"
colnames(OUT)[2] <- "QUATERLY"
colnames(OUT)[3] <- "OUT"
OUT$DATA <- format(as.Date(OUT$DATA), "%Y-%m")
OUT$DATA <- as.Date(paste0(OUT$DATA, "-01"))
OUT$ln_OUT <- log(OUT$OUT)

# ------------------------------------------------------------
# PIB DESAZONALIZADO (X-13-ARIMA-SEATS)
# ------------------------------------------------------------
# Série bruta em nível (trimestral)
pib_ts_nivel <- ts(OUT$OUT,
                   start = c(year(OUT$DATA[1]), quarter(OUT$DATA[1])),
                   frequency = 4)

# X-13: dessazonalização automática + ajuste de outliers
x13_fit        <- seas(pib_ts_nivel)
pib_sa         <- final(x13_fit)          # série dessazonalizada em nível
pib_sa_ln      <- log(pib_sa)             # log da série SA

cat("X-13 concluído. Fator sazonal médio (abs):",
    round(mean(abs(as.numeric(series(x13_fit, "s10")) - 1), na.rm = TRUE), 4), "\n")

# ------------------------------------------------------------
# HIATO DO PRODUTO — FILTRO DE KALMAN UNIVARIADO
# (Local Level + Slope = tendência I(2) + ciclo estacionário)
# ------------------------------------------------------------
# Modelo de espaço de estados:
#   y_t      = mu_t + x_t + e_t        (observação)
#   mu_t     = mu_{t-1} + nu_t + w_mu  (nível/potencial)
#   nu_t     = nu_{t-1} + w_nu         (taxa de crescimento)
#   x_t      = phi*x_{t-1} + w_x       (hiato)
#
# phi calibrado em 0.85 (ciclo trimestral típico)
# Os três sigma's estimados por MV

buildPIB <- function(params) {
  sigma_e  <- exp(params[1])   # ruído de medição
  sigma_mu <- exp(params[2])   # choque de nível
  sigma_nu <- exp(params[3])   # choque de drift
  sigma_x  <- exp(params[4])   # choque de hiato
  phi      <- plogis(params[5]) * 0.90 + 0.05  # ∈ (0.05, 0.95)
  
  # Estados: [mu, nu, x]  — dimensão 3
  GG <- matrix(c(
    1, 1, 0,
    0, 1, 0,
    0, 0, phi
  ), nrow = 3, byrow = TRUE)
  
  FF <- matrix(c(1, 0, 1), nrow = 1)
  
  W <- diag(c(sigma_mu^2, sigma_nu^2, sigma_x^2))
  V <- matrix(sigma_e^2, 1, 1)
  
  # Condição inicial DIFUSA para mu e x — deixa os dados identificar o ciclo.
  # C0[1,1] grande: nível inicial incerto (filtro aprende rápido)
  # C0[2,2] pequeno: crescimento médio é razoavelmente conhecido
  # C0[3,3] GRANDE (variância estacionária do AR(1)): hiato não é forçado a zero
  var_x_stac <- sigma_x^2 / max(1 - phi^2, 1e-6)  # variância estacionária do ciclo
  m0 <- c(as.numeric(pib_sa_ln)[1],
          mean(diff(as.numeric(pib_sa_ln)), na.rm = TRUE),
          0)                             # media zero p/ ciclo — correto
  C0 <- diag(c(10,            # mu: difuso
               0.01,          # nu: razoavelmente conhecido
               var_x_stac))   # x:  variância estacionária do processo
  
  dlm(FF = FF, GG = GG, W = W, V = V, m0 = m0, C0 = C0)
}

neg_ll_pib <- function(params) {
  tryCatch({
    mod <- buildPIB(params)
    ll  <- dlmLL(as.numeric(pib_sa_ln), mod)
    if (!is.finite(ll)) return(1e10)
    return(-ll)
  }, error = function(e) 1e10)
}

init_pib <- c(
  log(0.003),           # sigma_e:  ruído de medição pequeno
  log(0.0005),          # sigma_mu: potencial varia SUAVEMENTE — chave p/ identificar ciclo
  log(0.0001),          # sigma_nu: drift muito estável
  log(0.010),           # sigma_x:  hiato tem variância relevante (maior que tendência)
  qlogis(0.85 / 0.90)   # phi ~ 0.85
)

cat("Estimando Filtro de Kalman para hiato do PIB SA...\n")

# Estágio 1: Nelder-Mead (exploração global)
fit_pib_s1 <- optim(init_pib, neg_ll_pib,
                    method  = "Nelder-Mead",
                    control = list(maxit = 30000, reltol = 1e-12))
cat("  Estágio 1 (Nelder-Mead):", ifelse(fit_pib_s1$convergence == 0, "OK", paste("cód.", fit_pib_s1$convergence)),
    "| negLL =", round(fit_pib_s1$value, 4), "\n")

# Estágio 2: L-BFGS-B com caixa — evita sigma's explodindo ou phi ≥ 1
lower_pib <- c(log(1e-6), log(1e-6), log(1e-6), log(1e-6), qlogis(0.30 / 0.90))
upper_pib <- c(log(0.10),  log(0.05),  log(0.01),  log(0.10),  qlogis(0.98 / 0.90))
fit_pib <- optim(fit_pib_s1$par, neg_ll_pib,
                 method  = "L-BFGS-B",
                 lower   = lower_pib,
                 upper   = upper_pib,
                 control = list(maxit = 5000, factr = 1e7))
cat("  Estágio 2 (L-BFGS-B):  ", ifelse(fit_pib$convergence == 0, "OK", paste("cód.", fit_pib$convergence)),
    "| negLL =", round(fit_pib$value, 4), "\n")
cat("Convergência PIB Kalman: estágio 2 =", ifelse(fit_pib$convergence == 0, "OK", paste("CÓDIGO", fit_pib$convergence)), "\n")

# Extração via smoother
mod_pib <- buildPIB(fit_pib$par)
kf_pib  <- dlmFilter(as.numeric(pib_sa_ln), mod_pib)
ks_pib  <- dlmSmooth(kf_pib)

estados_pib  <- ks_pib$s[-1, ]          # T x 3
tendencia_ln    <- estados_pib[, 1]      # mu_t  = potencial (log)
g_estimado_pib  <- estados_pib[, 2]      # nu_t  = crescimento do potencial
ciclo_ln        <- estados_pib[, 3]      # x_t   = hiato (log)
tendencia_nivel <- exp(tendencia_ln)

phi_est <- plogis(fit_pib$par[5]) * 0.90 + 0.05
cat(sprintf("  phi (persistência hiato)  = %.4f\n", phi_est))
cat(sprintf("  sigma_e (medição)         = %.5f\n", exp(fit_pib$par[1])))
cat(sprintf("  sigma_mu (nível)          = %.5f\n", exp(fit_pib$par[2])))
cat(sprintf("  sigma_nu (drift)          = %.5f\n", exp(fit_pib$par[3])))
cat(sprintf("  sigma_x (hiato)           = %.5f\n", exp(fit_pib$par[4])))

OUT$pib_sa          <- as.numeric(pib_sa)         # nível dessazonalizado
OUT$ln_OUT_sa       <- as.numeric(pib_sa_ln)      # log dessazonalizado
OUT$tendencia_ln    <- tendencia_ln
OUT$g_estimado      <- g_estimado_pib
OUT$ciclo_ln        <- ciclo_ln
OUT$tendencia_nivel <- tendencia_nivel
OUT$hiato_percent   <- ciclo_ln * 100             # ciclo já é desvio log ≈ %
OUT$hiato_bruto     <- ciclo_ln

DFR <- read_csv("C:/Users/KEVIN/Desktop/Lições FGV/8 Semestre/Monetaria/Dados/DFR.csv")
colnames(DFR)[1] <- "DATA"
colnames(DFR)[3] <- "DFR"
DFR <- DFR[, -2]
DFR$DATA <- as.Date(DFR$DATA)
datas_completas <- data.frame(DATA = seq(min(DFR$DATA), max(DFR$DATA), by = "day"))
DFR$DFR <- as.numeric(DFR$DFR)

DFR <- datas_completas %>%
  left_join(DFR, by = "DATA") %>%
  fill(everything(), .direction = "down")

DFR <- DFR %>%
  mutate(ano = year(DATA), mes = month(DATA)) %>%
  group_by(ano, mes) %>%
  summarise(DFR = mean(DFR, na.rm = TRUE), .groups = "drop") %>%
  mutate(DATA = make_date(ano, mes, 1)) %>%
  select(DATA, DFR) %>%
  mutate(DFR = ifelse(DFR < 0, 0, DFR))

META <- data.frame(DATA = DFR$DATA, META = 2.0)

# Interpolação mensal do PIB (trimestral → mensal)
datas_mensais <- data.frame(DATA = seq(min(OUT$DATA), max(OUT$DATA), by = "month"))
OUT_mensal <- datas_mensais %>%
  left_join(OUT, by = "DATA") %>%
  mutate(
    OUT          = approx(DATA, OUT,          xout = DATA, method = "linear")$y,
    pib_sa       = approx(DATA, pib_sa,       xout = DATA, method = "linear")$y,
    ln_OUT       = approx(DATA, ln_OUT,       xout = DATA, method = "linear")$y,
    ln_OUT_sa    = approx(DATA, ln_OUT_sa,    xout = DATA, method = "linear")$y,
    tendencia_ln = approx(DATA, tendencia_ln, xout = DATA, method = "linear")$y,
    ciclo_ln     = approx(DATA, ciclo_ln,     xout = DATA, method = "linear")$y,
    tendencia_nivel = approx(DATA, tendencia_nivel, xout = DATA, method = "linear")$y,
    hiato_bruto  = approx(DATA, hiato_bruto,  xout = DATA, method = "linear")$y,
    hiato_percent = approx(DATA, hiato_percent, xout = DATA, method = "linear")$y
  )

base_final <- INFLA %>%
  full_join(DFR,       by = "DATA") %>%
  full_join(META,      by = "DATA") %>%
  full_join(OUT_mensal, by = "DATA") %>%
  arrange(DATA) %>%
  filter(DATA >= as.Date("1999-01-01"))

base_final$HICP <- as.numeric(gsub(",", ".", base_final$HICP))

# ------------------------------------------------------------
# 2. PREPARAR DADOS PARA O MODELO HLW
# ------------------------------------------------------------

preparar_dados_hlw <- function(base) {
  base %>%
    arrange(DATA) %>%
    transmute(
      date       = DATA,
      y          = ln_OUT_sa,        # ← log do PIB DESSAZONALIZADO
      y_star     = tendencia_ln,
      gap        = hiato_bruto,
      gap_percent = hiato_percent,
      inflation  = HICP,
      interest   = DFR
    ) %>%
    na.omit()
}

dados_hlw <- preparar_dados_hlw(base_final)

dados_hlw_clean <- dados_hlw %>%
  filter(!is.na(y), !is.na(inflation), !is.na(interest)) %>%
  arrange(date)

cat("Observações no dataset limpo:", nrow(dados_hlw_clean), "\n")
cat("Período:", format(min(dados_hlw_clean$date)), "a", format(max(dados_hlw_clean$date)), "\n")

# ------------------------------------------------------------
# 3. CONSTRUÇÃO DO MODELO HLW (estado-espaço)
# ------------------------------------------------------------
# Estados:      [x_t,  y*_t,  g_t,  r*_t]
#  x_t  = hiato do produto
#  y*_t = produto potencial (log)
#  g_t  = taxa de crescimento do potencial
#  r*_t = juro neutro
#
# Observações:  [y_t,  π_t,  r_t]
#  y_t  = PIB observado (log)
#  π_t  = inflação
#  r_t  = juro real ex-post (DFR - inflação)  ← ancora r*!
# ------------------------------------------------------------

# ============================================================
# MODELO HLW CORRIGIDO — calibração parcial + L-BFGS-B
# ============================================================

buildHLW <- function(params, dados) {
  
  # Apenas 5 parâmetros livres — o resto calibrado
  beta1       <- plogis(params[1]) * 0.90 + 0.05  # ∈ (0.05, 0.95)
  kappa       <- exp(params[2])                    # > 0
  sigma_pi    <- exp(params[3])                    # > 0
  sigma_g     <- exp(params[4])                    # > 0
  sigma_rstar <- exp(params[5])                    # > 0
  
  # Parâmetros CALIBRADOS (não estimados)
  lambda      <- 0.10    # ligação r*~g: fraca e estável
  sigma_x     <- 0.005   # ruído do hiato: pequeno
  sigma_ystar <- 0.002   # potencial varia suavemente
  sigma_r_meas <- 0.50   # ruído de medição do juro real
  
  # Transição GG (4x4) — autovalores todos < 1
  # x*    = beta1 * x_{t-1}
  # ystar = ystar_{t-1} + g_{t-1}
  # g     = 0.95 * g_{t-1}          ← amortecido: evita drift
  # rstar = 0.95*rstar_{t-1} + 0.05*g_{t-1}  ← média ponderada estável
  GG <- matrix(c(
    beta1, 0,    0,    0,
    0,     1,    1,    0,
    0,     0,    0.95, 0,
    0,     0,    lambda, 0.95
  ), nrow = 4, byrow = TRUE)
  
  # Observação FF (3x4)
  FF <- matrix(c(
    1,     1, 0, 0,
    kappa, 0, 0, 0,
    0,     0, 0, 1
  ), nrow = 3, byrow = TRUE)
  
  # Covariâncias de estado W e medição V
  W <- diag(c(sigma_x^2, sigma_ystar^2, sigma_g^2, sigma_rstar^2))
  V <- diag(c(1e-6, sigma_pi^2, sigma_r_meas^2))
  
  # Condições iniciais informativas
  r_init <- mean(tail(dados$interest - dados$inflation, 36), na.rm = TRUE)
  r_init <- ifelse(is.finite(r_init), r_init, 0.5)
  
  g_init <- mean(diff(head(dados$y, 25)), na.rm = TRUE)
  g_init <- ifelse(is.finite(g_init) && abs(g_init) < 0.1, g_init, 0.003)
  
  m0 <- c(0, dados$y[1], g_init, r_init)
  C0 <- diag(c(0.001, 0.01, 1e-5, 0.1))
  
  dlm(FF = FF, GG = GG, W = W, V = V, m0 = m0, C0 = C0)
}

# Função de verossimilhança — apenas 5 params livres
neg_loglik <- function(params, dados) {
  tryCatch({
    mod <- buildHLW(params, dados)
    
    # Verificar autovalores antes de filtrar
    av <- abs(eigen(mod$GG, only.values = TRUE)$values)
    if (any(av >= 1.0)) return(1e10)
    
    r_real <- dados$interest - dados$inflation
    obs    <- cbind(dados$y, dados$inflation, r_real)
    
    ll <- dlmLL(obs, mod)
    if (!is.finite(ll) || ll > 1e8) return(1e10)
    return(-ll)
    
  }, error = function(e) 1e10)
}

# Chutes iniciais razoáveis para 5 parâmetros
init_params <- c(
  qlogis(0.70 / 0.90),  # beta1 → ~0.70
  log(0.10),             # kappa
  log(0.30),             # sigma_pi
  log(0.001),            # sigma_g
  log(0.005)             # sigma_rstar
)

cat("Estimando modelo HLW (calibração parcial)...\n")

fit_hlw <- optim(
  par     = init_params,
  fn      = neg_loglik,
  dados   = dados_hlw_clean,
  method  = "Nelder-Mead",
  control = list(maxit = 50000, reltol = 1e-12, abstol = 1e-12)
)

cat("Convergência:", ifelse(fit_hlw$convergence == 0, "OK", 
                            paste("CÓDIGO", fit_hlw$convergence)), "\n")
cat("Neg-loglik:", fit_hlw$value, "\n")

# Parâmetros recuperados
p <- fit_hlw$par
cat("\nParâmetros estimados:\n")
cat("  beta1    =", round(plogis(p[1]) * 0.90 + 0.05, 4), "\n")
cat("  kappa    =", round(exp(p[2]), 4), "\n")
cat("  sigma_pi =", round(exp(p[3]), 4), "\n")
cat("  sigma_g  =", round(exp(p[4]), 6), "\n")
cat("  sigma_r* =", round(exp(p[5]), 6), "\n")

# Verificar autovalores do modelo final
mod_final <- buildHLW(fit_hlw$par, dados_hlw_clean)
cat("\nAutovalores GG:", round(eigen(mod_final$GG)$values, 4), "\n")

fit_hlw <- optim(
  par     = init_params,
  fn      = neg_loglik,
  dados   = dados_hlw_clean,
  method  = "Nelder-Mead",
  control = list(maxit = 20000, reltol = 1e-10, trace = 0)
)

# ------------------------------------------------------------
# 4. LOG-VEROSSIMILHANÇA NEGATIVA
# ------------------------------------------------------------

neg_loglik <- function(params, dados) {
  tryCatch({
    mod <- buildHLW(params, dados)
    
    # 3 séries observadas: PIB log, inflação, juro real
    r_real <- dados$interest - dados$inflation
    obs    <- cbind(dados$y, dados$inflation, r_real)   # T x 3
    
    ll <- dlmLL(obs, mod)
    
    if (!is.finite(ll)) return(1e10)
    return(-ll)
    
  }, error = function(e) 1e10)
}

# ------------------------------------------------------------
# 5. ESTIMAÇÃO POR MÁXIMA VEROSSIMILHANÇA
# ------------------------------------------------------------

cat("\nEstimando parâmetros HLW por máxima verossimilhança...\n")

init_params <- c(
  1.0,        # logit(beta1)  → beta1 ≈ 0.73
  log(0.10),  # log(beta2)    → beta2 ≈ 0.10
  log(0.10),  # log(kappa)    → kappa ≈ 0.10
  log(4.00),  # log(lambda)   → lambda ≈ 4
  log(0.020), # log(sigma_x)
  log(0.010), # log(sigma_pi)
  log(0.010), # log(sigma_r)
  log(0.005), # log(sigma_ystar)
  log(0.005), # log(sigma_g)
  log(0.002)  # log(sigma_rstar)
)

fit_hlw <- optim(
  par     = init_params,
  fn      = neg_loglik,
  dados   = dados_hlw_clean,
  method  = "Nelder-Mead",
  control = list(maxit = 10000, reltol = 1e-9, trace = 0)
)

cat("Convergência:", ifelse(fit_hlw$convergence == 0, "SIM ✓", "NÃO - aumentar maxit"), "\n")
cat("Log-lik final:", -fit_hlw$value, "\n")

# Parâmetros estimados (em escala original)
beta1_est  <- plogis(fit_hlw$par[1])
beta2_est  <- exp(fit_hlw$par[2])
kappa_est  <- exp(fit_hlw$par[3])
lambda_est <- exp(fit_hlw$par[4])

cat("\nParâmetros estruturais estimados:\n")
cat("  beta1  (persistência hiato):", round(beta1_est,  4), "\n")
cat("  beta2  (sensib. juro real): ", round(beta2_est,  4), "\n")
cat("  kappa  (inclinação Phillips):", round(kappa_est, 4), "\n")
cat("  lambda (ligação r*~g):       ", round(lambda_est, 4), "\n")

# ------------------------------------------------------------
# 6. EXTRAÇÃO DO R* VIA FILTRO DE KALMAN + SMOOTHER
# ------------------------------------------------------------

extrair_rstar <- function(fit, dados) {
  
  mod    <- buildHLW(fit$par, dados)
  r_real <- dados$interest - dados$inflation
  obs    <- cbind(dados$y, dados$inflation, r_real)   # T x 3  ← mesma dimensão do GG!
  
  # Filtro de Kalman (estimativa em tempo real)
  kf <- dlmFilter(obs, mod)
  
  # Smoother de Kalman (usa toda a amostra — mais suave)
  ks <- dlmSmooth(kf)
  
  # Estados suavizados (remover linha extra do estado inicial)
  estados_smooth <- ks$s[-1, ]           # T x 4
  estados_filter <- kf$m[-1, ]          # T x 4
  
  dados$rstar_smooth       <- estados_smooth[, 4]
  dados$rstar_filter       <- estados_filter[, 4]
  dados$hiato_estimado     <- estados_smooth[, 1]
  dados$potencial_estimado <- estados_smooth[, 2]
  dados$g_estimado         <- estados_smooth[, 3]
  
  # Bandas de incerteza ±2 desvios-padrão
  vars_smooth <- dlmSvd2var(ks$U.S, ks$D.S)
  sd_rstar <- sapply(vars_smooth[-1], function(v) sqrt(abs(v[4, 4])))
  
  dados$rstar_lb <- dados$rstar_smooth - 2 * sd_rstar
  dados$rstar_ub <- dados$rstar_smooth + 2 * sd_rstar
  
  return(dados)
}

resultados <- extrair_rstar(fit_hlw, dados_hlw_clean)

cat("\nResultados - r* (últimas 12 observações):\n")
print(tail(resultados[, c("date", "rstar_smooth", "rstar_lb", "rstar_ub")], 12))

# ------------------------------------------------------------
# 7. GRÁFICO DO R* ESTIMADO
# ------------------------------------------------------------

ggplot(resultados, aes(x = date)) +
  geom_ribbon(aes(ymin = rstar_lb, ymax = rstar_ub), 
              fill = "steelblue", alpha = 0.25) +
  geom_line(aes(y = rstar_smooth, color = "r* (smoother)"), linewidth = 1) +
  geom_line(aes(y = rstar_filter, color = "r* (filtro)"),  
            linewidth = 0.6, linetype = "dashed") +
  geom_line(aes(y = interest - inflation, color = "Juro real observado"), 
            linewidth = 0.5, alpha = 0.6) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "gray40") +
  scale_color_manual(values = c(
    "r* (smoother)"        = "steelblue",
    "r* (filtro)"          = "navy",
    "Juro real observado"  = "firebrick"
  )) +
  labs(
    title    = "Juro Neutro (r*) - Zona do Euro",
    subtitle = "Modelo Holston-Laubach-Williams | Filtro de Kalman",
    x        = NULL,
    y        = "Taxa real (%)",
    color    = NULL,
    caption  = "Fonte: BCE/Eurostat. Banda = ±2 desvios-padrão do smoother."
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

ggplot(resultados, aes(x = date)) +
  geom_line(aes(y = rstar_ub, color = "r* (limite superior)"), linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "gray40") +
  scale_color_manual(values = c("r* (limite superior)" = "steelblue")) +
  labs(
    title    = "Juro Neutro (r*) - Limite Superior",
    subtitle = "Modelo Holston-Laubach-Williams | Filtro de Kalman",
    x        = NULL,
    y        = "Taxa real (%)",
    color    = NULL,
    caption  = "Fonte: BCE/Eurostat. Limite superior (r* + 2 desvios-padrão)"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")


# ============================================================
# BLOCO EXTRA — Adicionar ao final do código HLW existente
# Kevin — FGV/EESP — Política Monetária
# Exporta: (1) dados para Excel, (2) r* fixo para simulação NK
# ============================================================

library(writexl)   # instalar se necessário: install.packages("writexl")

# ------------------------------------------------------------
# A. EXTRAIR VARIÁVEIS PARA O EXCEL
# ------------------------------------------------------------
# Usa dados_hlw_clean que já existe no ambiente após rodar o HLW

dados_export <- dados_hlw_clean %>%
  mutate(
    juro_real_expost = interest - inflation,   # DFR - Core (ex-post)
    meta_inflacao    = 2.0                     # BCE: meta simétrica 2%
  ) %>%
  select(
    Data             = date,
    Hiato_Produto_pct = gap_percent,           # hiato HP em % do potencial
    Inflacao_Core    = inflation,              # HICP core % a.a.
    Taxa_Juros_DFR   = interest,              # DFR BCE % a.a.
    Meta_Inflacao    = meta_inflacao,          # 2.0% fixo
    Juro_Real_Expost = juro_real_expost        # DFR - Core
  ) %>%
  arrange(Data)

cat("=== Preview dos dados a exportar (últimas 8 linhas) ===\n")
print(tail(dados_export, 8))

# Exportar como Excel
write_xlsx(
  list(Dados_NK_Euro = dados_export),
  path = "C:/Users/KEVIN/Desktop/Lições FGV/8 Semestre/Monetaria/Dados/dados_nk_euro_R.xlsx")
cat("\nExcel exportado: dados_nk_euro_R.xlsx\n")

# ------------------------------------------------------------
# B. CALCULAR R* FIXO PARA A SIMULAÇÃO NK
# ------------------------------------------------------------

# Período pré-ZLB: 1999 até junho/2014 (antes do DFR negativo)
pre_zlb <- dados_export %>%
  filter(Data < as.Date("2014-06-01"))

# Período recente: 2023 em diante
recente <- dados_export %>%
  filter(Data >= as.Date("2023-01-01"))

# Estimativas
r_media_total  <- mean(dados_export$Juro_Real_Expost, na.rm = TRUE)
r_pre_zlb      <- mean(pre_zlb$Juro_Real_Expost,      na.rm = TRUE)
r_recente      <- mean(recente$Juro_Real_Expost,       na.rm = TRUE)
r_mediana      <- median(dados_export$Juro_Real_Expost, na.rm = TRUE)
r_fs2023       <- 0.48   # Ferreira & Shousha (2023), EA 2024H2 — RECOMENDADO
r_lane_bce     <- 0.50   # Lane (2024), BCE

cat("\n=== Estimativas de r* (% ao ano, real) ===\n")
cat(sprintf("  Média histórica completa  (1999-hoje):  %+.2f%%\n", r_media_total))
cat(sprintf("  Média pré-ZLB            (1999-2014):  %+.2f%%\n", r_pre_zlb))
cat(sprintf("  Média recente            (2023-hoje):  %+.2f%%\n", r_recente))
cat(sprintf("  Mediana histórica                   :  %+.2f%%\n", r_mediana))
cat(sprintf("  Ferreira & Shousha (2023) EA 2024H2:  %+.2f%%  ← RECOMENDADO\n", r_fs2023))
cat(sprintf("  Lane/BCE (2024)                     :  %+.2f%%\n", r_lane_bce))

# Valor escolhido para a simulação
rstar_simulacao_anual    <- r_fs2023          # % ao ano
rstar_simulacao_periodo  <- rstar_simulacao_anual / 12  # % por mês (frequência dos dados)

cat("\n=== VALOR PARA USAR NO EXCEL DE SIMULAÇÃO ===\n")
cat(sprintf("  r* = %.4f%% ao ano  →  %.6f%% por período (mensal)\n",
            rstar_simulacao_anual, rstar_simulacao_periodo))
cat("  No Excel (aba Params, linha rstar): insira", round(rstar_simulacao_anual, 4), "\n")
cat("  O Excel converte automaticamente se annualized_input = 1\n")

# Extrair Base
base_trimestral <- dados_export %>%
  mutate(
    ano = year(Data),
    trimestre = quarter(Data)
  ) %>%
  group_by(ano, trimestre) %>%
  filter(month(Data) == max(month(Data))) %>%  
  ungroup() %>%
  select(
    Data,
    Hiato_Produto_pct,
    Inflacao_Core,
    Taxa_Juros_DFR
  ) %>%
  distinct() %>%  
  arrange(Data)

base_final_trimestral <- base_trimestral %>%
  select(-Data) %>%                                    
  rename(x = Hiato_Produto_pct,                        
         i = Taxa_Juros_DFR,
         pi = Inflacao_Core)        


write_xlsx(
  list(base_trimestral = base_trimestral),
  path = "C:/Users/KEVIN/Desktop/Lições FGV/8 Semestre/Monetaria/Dados/base_trimestral.xlsx")
cat("\nExcel exportado: base_trimestral.xlsx\n")

write.csv(base_final_trimestral,
          "C:/Users/KEVIN/Desktop/Lições FGV/8 Semestre/Monetaria/Dados/base_final_trimestral.csv",
          row.names = FALSE)
cat("CSV exportado: base_final_trimestral.csv\n")

# Plot Hiato
hiato_plot <- data.frame(
  date = OUT$DATA,
  hiato_percent = OUT$hiato_percent,
  hiato_bruto = OUT$hiato_bruto,
  pib_observado = OUT$pib_sa,            # PIB dessazonalizado
  pib_potencial = OUT$tendencia_nivel
)

ggplot(hiato_plot, aes(x = date)) +
  # Área com gradiente suave
  geom_ribbon(aes(ymin = 0, ymax = hiato_percent), 
              fill = "gray70", alpha = 0.4) +
  # Linha principal do hiato
  geom_line(aes(y = hiato_percent), color = "#2c3e50", linewidth = 1.2) +
  # Linha de referência zero
  geom_hline(yintercept = 0, linetype = "solid", color = "#7f8c8d", linewidth = 0.6) +
  # Pontos nos máximos e mínimos locais (opcional)
  geom_point(data = hiato_plot %>% 
               filter(hiato_percent == max(hiato_percent) | 
                        hiato_percent == min(hiato_percent) |
                        (abs(hiato_percent) > 1 & abs(hiato_percent) < 1.1)),
             aes(y = hiato_percent), color = "#e74c3c", size = 1.5, alpha = 0.7) +
  # Linha de tendência suave
  geom_smooth(aes(y = hiato_percent), method = "loess", se = FALSE, 
              color = "#3498db", linewidth = 0.5, linetype = "dotted", alpha = 0.6) +
  # Escala de cores monocromática
  scale_color_gradient2(low = "#2c3e50", mid = "#95a5a6", high = "#2c3e50") +
  labs(
    title = "Output Gap | Zona do Euro",
    subtitle = "Filtro de Kalman (Local Level + Slope) | PIB dessazonalizado (X-13) | Desvios do PIB potencial",
    x = NULL,
    y = NULL,
    caption = "Fonte: BCE/Eurostat"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    # Remover grid desnecessário
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#ecf0f1", linewidth = 0.4),
    # Estilo do título
    plot.title = element_text(face = "bold", size = 16, color = "#2c3e50", hjust = 0),
    plot.subtitle = element_text(size = 10, color = "#7f8c8d", hjust = 0, margin = margin(b = 15)),
    plot.caption = element_text(size = 8, color = "#bdc3c7", hjust = 1, margin = margin(t = 10)),
    # Eixos
    axis.line = element_line(color = "#bdc3c7", linewidth = 0.3),
    axis.ticks = element_line(color = "#bdc3c7"),
    axis.text = element_text(color = "#34495e"),
    # Fundo
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  ) +
  # Adicionar anotações de recessão mais suaves
  annotate("rect", 
           xmin = as.Date(c("2008-04-01", "2011-07-01", "2020-03-01")), 
           xmax = as.Date(c("2009-06-01", "2013-06-01", "2021-06-01")), 
           ymin = -Inf, ymax = Inf, 
           alpha = 0.08, fill = "#34495e") +
  annotate("text", 
           x = as.Date(c("2008-10-01", "2012-10-01", "2020-07-01")), 
           y = max(hiato_plot$hiato_percent, na.rm = TRUE) * 0.9, 
           label = c("GFC", "Euro Crisis", "COVID-19"),
           size = 3, color = "#7f8c8d", fontface = "italic")
