% ========================================================================
% ue_nk_bayesiano.mod
% Modelo Novo-Keynesiano Minimo - Zona do Euro
% ESTIMACAO BAYESIANA (Smets & Wouters 2003 como referencia de priors)
%
% COMO RODAR:
%   1. Coloque este arquivo e observables.csv na mesma pasta
%   2. No MATLAB/Octave: cd ate a pasta e rode: dynare ue_nk_bayesiano
%
% DADOS: observables.csv
%   - pi e i ja estao em desvios do target/SS (decimal trimestral)
%   - x e o hiato do produto (log-desvio do potencial)
%
% LOGICA BAYESIANA:
%   - Prior  : crenca inicial baseada na literatura (S&W 2003, HLW 2017)
%   - Likelihood: o quanto os dados da ZE favorecem cada valor
%   - Posterior : combinacao dos dois -> parametros "aprendem" dos dados
%   - Forecast  : usa a posterior -> muito mais informativo que modo=0
% ========================================================================

% ------------------------------------------------------------------------
% BLOCO 1: VARIAVEIS
% ------------------------------------------------------------------------
var x pi i;
varexo e_x e_pi e_i;

% ------------------------------------------------------------------------
% BLOCO 2: PARAMETROS
% beta e fixado (determinado por rstar da literatura HLW)
% Os demais serao estimados via MCMC no bloco estimated_params
% ------------------------------------------------------------------------
parameters beta sigma kappa rho_i phi_pi phi_x rstar;

rstar  = 0.0025;        % fixo: 1% a.a. -> 0.25% trim (HLW para EUR)
beta   = 1/(1+rstar);   % fixo: ~0.9975

% Valores iniciais (serao atualizados pela posterior)
sigma  = 1.2;
kappa  = 0.08;
phi_pi = 1.7;
phi_x  = 0.175;
rho_i  = 0.85;

% ------------------------------------------------------------------------
% BLOCO 3: MODELO (linearizado em torno do SS demediado)
% ------------------------------------------------------------------------
model(linear);

// IS - curva de demanda
x = x(+1) - (1/sigma)*( i - pi(+1) - rstar ) + e_x;

// NKPC - curva de Phillips Novo-Keynesiana
pi = beta*pi(+1) + kappa*x + e_pi;

// Regra de Taylor com smoothing
i = rho_i*i(-1) + (1-rho_i)*( rstar + phi_pi*pi + phi_x*x ) + e_i;

end;

% ------------------------------------------------------------------------
% BLOCO 4: CHOQUES (valores iniciais; stderr sera estimado)
% ------------------------------------------------------------------------
shocks;
var e_x;  stderr 0.005;
var e_pi; stderr 0.0025;
var e_i;  stderr 0.002;
end;

% ------------------------------------------------------------------------
% BLOCO 5: VERIFICACOES
% ------------------------------------------------------------------------
steady;
check;

% ------------------------------------------------------------------------
% BLOCO 6: PRIORS DOS PARAMETROS
%
% Formato: nome, valor_inicial, prior_mean, prior_std, distribuicao
%   normal_pdf  : para parametros em R (sem restricao de sinal forte)
%   beta_pdf    : para parametros em (0,1) como rho_i, kappa
%   inv_gamma_pdf: para desvios-padrao dos choques (sempre positivos)
%
% JUSTIFICATIVAS:
%   sigma  ~ N(1.2, 0.15)  : EIS literatura macro/financas UE; S&W(2003)
%   kappa  ~ B(0.08, 0.02) : rigidez Calvo moderada para UE (theta~0.75)
%   phi_pi ~ N(1.70, 0.15) : principio de Taylor; BCE historicamente ~1.7
%   phi_x  ~ N(0.175,0.05) : BCE reage pouco ao hiato vs inflacao
%   rho_i  ~ B(0.85, 0.05) : smoothing alto; BCE muito gradualista
%   stderr e_x  ~ IG(0.005, inf): amplitude choque demanda
%   stderr e_pi ~ IG(0.0025,inf): amplitude choque custo
%   stderr e_i  ~ IG(0.002, inf): amplitude choque politica
% ------------------------------------------------------------------------
estimated_params;

sigma,   1.2,   normal_pdf,   1.2,  0.15;
kappa,   0.08,  beta_pdf,     0.08, 0.02;
phi_pi,  1.7,   normal_pdf,   1.7,  0.15;
phi_x,   0.175, normal_pdf,   0.175,0.05;
rho_i,   0.85,  beta_pdf,     0.85, 0.05;

stderr e_x,  0.005,  inv_gamma_pdf, 0.005,  inf;
stderr e_pi, 0.0025, inv_gamma_pdf, 0.0025, inf;
stderr e_i,  0.002,  inv_gamma_pdf, 0.002,  inf;

end;

% ------------------------------------------------------------------------
% BLOCO 7: VARIAVEIS OBSERVADAS
% Devem coincidir exatamente com as colunas do CSV (demediadas)
% ------------------------------------------------------------------------
varobs pi i x;

% ------------------------------------------------------------------------
% BLOCO 8: ESTIMACAO BAYESIANA
%
% mode_compute=6 : otimizador Monte Carlo (robusto para NK pequenos)
% mh_replic=20000: numero de draws MCMC (aumente para 50000 se tiver tempo)
% mh_nblocks=2   : duas cadeias Markov independentes (convergencia mais segura)
% mh_jscale=0.4  : escala de salto do MH (ajuste se taxa de aceitacao < 20%)
% smoother        : gera SmoothedVariables para reconstruir historico
% forecast=8      : 8 trimestres a frente usando a posterior
% bayesian_irf    : IRFs com bandas de credibilidade da posterior
% irf=20          : horizonte das IRFs
% ------------------------------------------------------------------------
estimation(
    datafile        = 'observables',
    mode_compute    = 6,
    mh_replic       = 20000,
    mh_nblocks      = 2,
    mh_jscale       = 0.4,
    smoother,
    forecast        = 40,
    bayesian_irf,
    irf             = 40
) x pi i;

% ------------------------------------------------------------------------
% BLOCO 9: GRAFICOS - HISTORICO (SMOOTHED) + FORECAST
% Reconverte para niveis brutos somando pi_target e i_ss
% ------------------------------------------------------------------------
pi_target = 0.005;   % 2% a.a. = 0.5% trim
i_ss      = 0.0075;  % rstar + pi_target

% --- Historico suavizado (Kalman smoother com posterior) ---
pi_hist = oo_.SmoothedVariables.pi(:) + pi_target;
i_hist  = oo_.SmoothedVariables.i(:)  + i_ss;
x_hist  = oo_.SmoothedVariables.x(:);

% --- Forecast: media posterior ---
pi_fcst = oo_.forecast.Mean.pi(:)   + pi_target;
i_fcst  = oo_.forecast.Mean.i(:)    + i_ss;
x_fcst  = oo_.forecast.Mean.x(:);

% --- Bandas de credibilidade 90% (HPD) ---
pi_lo = oo_.forecast.HPDinf.pi(:)   + pi_target;
pi_hi = oo_.forecast.HPDsup.pi(:)   + pi_target;
i_lo  = oo_.forecast.HPDinf.i(:)    + i_ss;
i_hi  = oo_.forecast.HPDsup.i(:)    + i_ss;
x_lo  = oo_.forecast.HPDinf.x(:);
x_hi  = oo_.forecast.HPDsup.x(:);

% --- Concatena historico + forecast ---
pi_full = [pi_hist; pi_fcst];
i_full  = [i_hist;  i_fcst];
x_full  = [x_hist;  x_fcst];

T_hist = length(pi_hist);
T_fcst = length(pi_fcst);
T_tot  = length(pi_full);

t_hist = (1:T_hist)';
t_fcst = (T_hist+1:T_tot)';

% --- FIGURA PRINCIPAL ---
figure('Name','Forecast Bayesiano UE NK','Position',[100 100 960 760]);

% Inflacao
subplot(3,1,1);
plot(t_hist, pi_hist, 'b-', 'LineWidth', 1.4); hold on;
fill([t_fcst; flipud(t_fcst)], [pi_lo; flipud(pi_hi)], ...
     [0.7 0.85 1], 'EdgeColor','none', 'FaceAlpha', 0.5);
plot(t_fcst, pi_fcst, 'r-', 'LineWidth', 1.4);
xline(T_hist, '--k', 'LineWidth', 1.0);
title('Inflacao (\pi_t): historico + forecast bayesiano [90% HPD]');
xlabel('trimestres'); ylabel('fracao trimestral');
legend('Historico (smoothed)','Banda 90% HPD','Forecast (media post.)','Location','northwest');
grid on;

% Juros
subplot(3,1,2);
plot(t_hist, i_hist, 'b-', 'LineWidth', 1.4); hold on;
fill([t_fcst; flipud(t_fcst)], [i_lo; flipud(i_hi)], ...
     [0.7 0.85 1], 'EdgeColor','none', 'FaceAlpha', 0.5);
plot(t_fcst, i_fcst, 'r-', 'LineWidth', 1.4);
xline(T_hist, '--k', 'LineWidth', 1.0);
title('Juros (i_t): historico + forecast bayesiano [90% HPD]');
xlabel('trimestres'); ylabel('fracao trimestral');
legend('Historico (smoothed)','Banda 90% HPD','Forecast (media post.)','Location','northwest');
grid on;

% Hiato
subplot(3,1,3);
plot(t_hist, x_hist, 'b-', 'LineWidth', 1.4); hold on;
fill([t_fcst; flipud(t_fcst)], [x_lo; flipud(x_hi)], ...
     [0.7 0.85 1], 'EdgeColor','none', 'FaceAlpha', 0.5);
plot(t_fcst, x_fcst, 'r-', 'LineWidth', 1.4);
xline(T_hist, '--k', 'LineWidth', 1.0);
title('Hiato (x_t): historico + forecast bayesiano [90% HPD]');
xlabel('trimestres'); ylabel('log(PIB) - log(PIB potencial)');
legend('Historico (smoothed)','Banda 90% HPD','Forecast (media post.)','Location','northwest');
grid on;

saveas(gcf, 'forecast_ue_nk_bayesiano.pdf');

% ------------------------------------------------------------------------
% BLOCO 10: TABELA DE PARAMETROS (posterior vs prior)
% Exporta para CSV para uso no relatorio
% ------------------------------------------------------------------------
param_names  = {'sigma','kappa','phi_pi','phi_x','rho_i', ...
                'se_ex','se_epi','se_ei'};

prior_mean   = [1.20, 0.08, 1.70, 0.175, 0.85, 0.005, 0.0025, 0.002];

post_mean    = [oo_.posterior_mean.parameters.sigma, ...
                oo_.posterior_mean.parameters.kappa, ...
                oo_.posterior_mean.parameters.phi_pi, ...
                oo_.posterior_mean.parameters.phi_x, ...
                oo_.posterior_mean.parameters.rho_i, ...
                oo_.posterior_mean.shocks_std.e_x, ...
                oo_.posterior_mean.shocks_std.e_pi, ...
                oo_.posterior_mean.shocks_std.e_i];

post_lo      = [oo_.posterior_hpdinf.parameters.sigma, ...
                oo_.posterior_hpdinf.parameters.kappa, ...
                oo_.posterior_hpdinf.parameters.phi_pi, ...
                oo_.posterior_hpdinf.parameters.phi_x, ...
                oo_.posterior_hpdinf.parameters.rho_i, ...
                oo_.posterior_hpdinf.shocks_std.e_x, ...
                oo_.posterior_hpdinf.shocks_std.e_pi, ...
                oo_.posterior_hpdinf.shocks_std.e_i];

post_hi      = [oo_.posterior_hpdsup.parameters.sigma, ...
                oo_.posterior_hpdsup.parameters.kappa, ...
                oo_.posterior_hpdsup.parameters.phi_pi, ...
                oo_.posterior_hpdsup.parameters.phi_x, ...
                oo_.posterior_hpdsup.parameters.rho_i, ...
                oo_.posterior_hpdsup.shocks_std.e_x, ...
                oo_.posterior_hpdsup.shocks_std.e_pi, ...
                oo_.posterior_hpdsup.shocks_std.e_i];

T_params = table(param_names', prior_mean', post_mean', post_lo', post_hi', ...
    'VariableNames', {'Parametro','Prior_Mean','Post_Mean','HPD_90_lo','HPD_90_hi'});

disp('=== POSTERIOR vs PRIOR ===');
disp(T_params);
writetable(T_params, 'posterior_parametros.csv');
