% ========================================================================
% ue_nk_demanda_corrigido.mod
% Modelo Novo-Keynesiano Minimo - Zona do Euro
% CORRECAO: dados demediados por (pi_target, i_ss) antes de entrar no modelo
%
% PROBLEMA ORIGINAL: quebra nos graficos de forecast
%   O modelo linear e uma expansao em torno do SS (pi=0, i=rstar).
%   Como os dados brutos tem pi ~0.5% trim e i ~0.5% trim,
%   o forecast colapsava instantaneamente ao SS do modelo.
%
% SOLUCAO:
%   1. Demeio os dados: pi_obs = pi_raw - pi_target; i_obs = i_raw - i_ss
%   2. Subo rstar de 0.001 para 0.0025 (~1% a.a., consistente com literatura
%      Zona do Euro pre-ZLB, Holston-Laubach-Williams 2017)
%   3. Mantenho phi_pi=1.7 > 1 (principio de Taylor, condicao B-K)
% ========================================================================

% ------------------------------------------------------------------------
% BLOCO 1: VARIAVEIS
% ------------------------------------------------------------------------
var x pi i;
varexo e_x e_pi e_i;

% ------------------------------------------------------------------------
% BLOCO 2: PARAMETROS
% RSTAR CORRIGIDO: literatura HLW para Area do Euro aponta r* ~ 0.5-1.5% a.a.
%   => 1% a.a. = 0.25% trim = 0.0025
% BETA: 1/(1+rstar) com rstar=0.0025 => beta=0.9975
% SIGMA: 1.2 (ligeiramente acima de 1, evidencia UE)
% KAPPA: 0.08 (rigidez moderada, Calvo theta~0.75 para UE)
% PHI_PI: 1.7 (acima de 1: principio de Taylor)
% PHI_X: 0.175 (BCE reage pouco ao hiato vs inflacao)
% RHO_I: 0.85 (smoothing alto, BCE historicamente gradualista)
% ------------------------------------------------------------------------
parameters beta sigma kappa rho_i phi_pi phi_x rstar;

rstar   = 0.0025;           % 1% a.a. -> 0.25% trim (HLW para EUR)
beta    = 1/(1+rstar);      % 0.99751
sigma   = 1.2;
kappa   = 0.08;
phi_pi  = 1.7;
phi_x   = 0.175;
rho_i   = 0.85;             % ligeiramente aumentado (BCE muito gradual)

% ------------------------------------------------------------------------
% BLOCO 3: MODELO (linearizado em torno do SS demediado)
% ------------------------------------------------------------------------
model(linear);

// IS - curva de demanda (pi e i sao desvios do target/SS)
x = x(+1) - (1/sigma)*( i - pi(+1) - rstar ) + e_x;

// NKPC
pi = beta*pi(+1) + kappa*x + e_pi;

// Regra de Taylor com smoothing
i = rho_i*i(-1) + (1-rho_i)*( rstar + phi_pi*pi + phi_x*x ) + e_i;

end;

% ------------------------------------------------------------------------
% BLOCO 4: CHOQUES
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
% BLOCO 6: FORECAST COM DADOS DEMEDIADOS
%
% IMPORTANTE: use o arquivo observables_demeaned.csv gerado pelo script
%   python (subtrai pi_target=0.005 de pi e i_ss=0.0075 de i).
% Os dados ja estao em desvios do SS, consistentes com o modelo linear.
% ------------------------------------------------------------------------
varobs pi i x;

estimation(datafile='observables', mode_compute=0,
            smoother, forecast=40) x pi i;

% ------------------------------------------------------------------------
% BLOCO 7: GRAFICOS - HISTORICO (SMOOTHED) + FORECAST
% Reconverte para niveis brutos somando de volta pi_target e i_ss
% ------------------------------------------------------------------------
pi_target = 0.005;    % alvo de inflacao: 2% a.a. = 0.5% trim
i_ss      = 0.0075;   % rstar + pi_target = 0.0025 + 0.005

pi_hist = oo_.SmoothedVariables.pi(:) + pi_target;
i_hist  = oo_.SmoothedVariables.i(:)  + i_ss;
x_hist  = oo_.SmoothedVariables.x(:);

pi_fcst = oo_.forecast.Mean.pi(:) + pi_target;
i_fcst  = oo_.forecast.Mean.i(:)  + i_ss;
x_fcst  = oo_.forecast.Mean.x(:);

pi_full = [pi_hist; pi_fcst];
i_full  = [i_hist;  i_fcst];
x_full  = [x_hist;  x_fcst];

T_hist = length(pi_hist);
T_tot  = length(pi_full);

figure('Name','Forecast UE NK - Corrigido','Position',[100 100 900 700]);

subplot(3,1,1);
plot(1:T_tot, pi_full, 'b-', 'LineWidth', 1.2); hold on;
plot([T_hist T_hist], ylim, '--r');
title('Inflacao (\pi_t) - historico + forecast ');
xlabel('trimestres'); ylabel('fracao trimestral');

subplot(3,1,2);
plot(1:T_tot, i_full, 'b-', 'LineWidth', 1.2); hold on;
plot([T_hist T_hist], ylim, '--r');
title('Juros (i_t) - historico + forecast ');
xlabel('trimestres'); ylabel('fracao trimestral');

subplot(3,1,3);
plot(1:T_tot, x_full, 'b-', 'LineWidth', 1.2); hold on;
plot([T_hist T_hist], ylim, '--r');
title('Hiato (x_t) - historico + forecast ');
xlabel('trimestres'); ylabel('log(PIB)-log(PIB potencial)');

saveas(gcf, 'forecast_ue_nk_corrigido.pdf');
