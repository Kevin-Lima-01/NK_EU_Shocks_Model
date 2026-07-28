% ========================================================================
% pos_processamento_produtividade.m  -  rodar APOS: dynare ue_nk_choque_produtividade
% Compativel com Octave - figuras numeradas explicitamente
%
% Adaptado de pos_processamento_demanda.m:
%   - Usa o choque exogeno e_a (produtividade) em vez de e_x
%   - IRFs extraidos de oo_.irfs.*_e_a
%   - Magnitude calibrada por 1 std historico do choque de produtividade
%     (aqui usamos std(x_hist) como proxy de referencia, ajustavel)
% ========================================================================

pi_target = 0.005;   % 2% a.a. em trimestral
i_ss      = 0.0075;  % 3% a.a. em trimestral

% -----------------------------------------------------------------------
% 1. HISTORICO (variaveis suavizadas pela estimacao)
% -----------------------------------------------------------------------
pi_hist = oo_.SmoothedVariables.pi(:) + pi_target;
i_hist  = oo_.SmoothedVariables.i(:)  + i_ss;
x_hist  = oo_.SmoothedVariables.x(:);
T_hist  = length(pi_hist);

% -----------------------------------------------------------------------
% 2. BASELINE (forecast sem choque)
% -----------------------------------------------------------------------
pi_base_raw = oo_.forecast.Mean.pi(:) + pi_target;
i_base_raw  = oo_.forecast.Mean.i(:)  + i_ss;
x_base_raw  = oo_.forecast.Mean.x(:);
T_fcst = length(pi_base_raw);   % deve ser 8

% Eixos de tempo
t_hist = (1 : T_hist)';
t_fcst = (T_hist+1 : T_hist+T_fcst)';

% Vetores para plotagem: junta ultimo ponto historico + forecast
t_join   = [T_hist;       t_fcst];
pi_base  = [pi_hist(end); pi_base_raw];
i_base   = [i_hist(end);  i_base_raw];
x_base   = [x_hist(end);  x_base_raw];

% -----------------------------------------------------------------------
% 3. CHOQUE DE PRODUTIVIDADE via IRFs
%    - IRFs em oo_.irfs sao gerados pelo stoch_simul (escala = 1 std)
%    - Usamos apenas e_a (choque de produtividade)
%    - Aplicamos UM unico choque no periodo 1 do forecast
%      com magnitude calibrada para desvio-padrao do hiato historico
% -----------------------------------------------------------------------
irf_x  = oo_.irfs.x_e_a(:);    % resposta de x  a e_a
irf_pi = oo_.irfs.pi_e_a(:);   % resposta de pi a e_a
irf_i  = oo_.irfs.i_e_a(:);    % resposta de i  a e_a
H_irf  = length(irf_x);        % horizonte das IRFs (20)

% Magnitude: choque de produtividade expresso em termos do tamanho REAL
% dos choques e_a estimados pelo smoother na amostra historica (mesma
% logica usada em pos_processamento_demanda.m e pos_processamento_
% choque_monetario.m), em vez de um alvo fixo e arbitrario para dx(1).
%
% mag = (desvio-padrao do e_a estimado historicamente) / (stderr de prior)
std_x      = std(x_hist);              % apenas referencia/print
e_a_hist   = oo_.SmoothedShocks.e_a(:);
std_e_a    = std(e_a_hist);
stderr_e_a = 0.010;                    % deve coincidir com 'stderr' de e_a no .mod
mag        = std_e_a / stderr_e_a;

% Acumula desvios sobre o baseline para cada periodo do forecast
delta_x  = zeros(T_fcst, 1);
delta_pi = zeros(T_fcst, 1);
delta_i  = zeros(T_fcst, 1);

% Choque unico em t=1: a IRF ja propaga os efeitos nos periodos seguintes
for t = 1 : min(T_fcst, H_irf)
    delta_x(t)  = mag * irf_x(t);
    delta_pi(t) = mag * irf_pi(t);
    delta_i(t)  = mag * irf_i(t);
end

% Cenario com choque: baseline + desvio
pi_cond_raw = pi_base_raw + delta_pi;
i_cond_raw  = i_base_raw  + delta_i;
x_cond_raw  = x_base_raw  + delta_x;

% Vetores para plotagem (mesma estrutura do baseline)
pi_cond = [pi_hist(end); pi_cond_raw];
i_cond  = [i_hist(end);  i_cond_raw];
x_cond  = [x_hist(end);  x_cond_raw];

% -----------------------------------------------------------------------
% Verificacao
% -----------------------------------------------------------------------
fprintf('\n--- Verificacao (choque de produtividade) ---\n');
fprintf('std(x_hist)   = %.5f  (apenas referencia)\n', std_x);
fprintf('std(e_a_hist) = %.5f  (desvio-padrao dos choques e_a estimados)\n', std_e_a);
fprintf('irf_x(1)      = %.5f\n', irf_x(1));
fprintf('irf_pi(1)     = %.5f\n', irf_pi(1));
fprintf('irf_i(1)      = %.5f\n', irf_i(1));
fprintf('magnitude     = %.4f  (em desvios-padrao de prior de e_a)\n', mag);
fprintf('delta_x(t=1)  = %.5f\n', delta_x(1));
fprintf('delta_x(t=2)  = %.5f\n', delta_x(2));
fprintf('delta_pi(t=1) = %.5f\n', delta_pi(1));
fprintf('delta_i(t=1)  = %.5f\n', delta_i(1));

% -----------------------------------------------------------------------
% 4. GRAFICOS
% -----------------------------------------------------------------------
xlo = 1;
xhi = t_fcst(end);
xv  = T_hist + 0.5;   % linha vertical: inicio do forecast

% == FIGURA 20: INFLACAO ==
vals = [pi_hist*400; pi_base*400; pi_cond*400];
ylo1 = min(vals) - 0.1*abs(min(vals));
yhi1 = max(vals) + 0.1*abs(max(vals));

figure(20); clf; hold on;
plot(t_hist, pi_hist*400,           'b-',  'LineWidth', 1.5);
plot(t_join, pi_base*400,           'k--', 'LineWidth', 1.3);
plot(t_join, pi_cond*400,           'r-',  'LineWidth', 2.0);
plot([xlo xhi], [pi_target*400 pi_target*400], 'g-.', 'LineWidth', 1.0);
plot([xv  xv],  [ylo1 yhi1],        'k:',  'LineWidth', 1.2);
xlim([xlo xhi]); ylim([ylo1 yhi1]);
title('Inflacao (\pi_t) - % a.a.');
xlabel('Trimestres'); ylabel('% a.a.');
legend('Historico','Baseline','Choque produtividade','Meta BCE 2%', ...
       'Inicio forecast','Location','northwest');
grid on; hold off;
print(20, 'fig_inflacao_prod.pdf', '-dpdf');
fprintf('Salvo: fig_inflacao_prod.pdf\n');

% == FIGURA 21: JUROS ==
vals = [i_hist*400; i_base*400; i_cond*400];
ylo2 = min(vals) - 0.1*abs(min(vals));
yhi2 = max(vals) + 0.1*abs(max(vals));

figure(21); clf; hold on;
plot(t_hist, i_hist*400,         'b-',  'LineWidth', 1.5);
plot(t_join, i_base*400,         'k--', 'LineWidth', 1.3);
plot(t_join, i_cond*400,         'r-',  'LineWidth', 2.0);
plot([xlo xhi], [i_ss*400 i_ss*400], 'g-.', 'LineWidth', 1.0);
plot([xv  xv],  [ylo2 yhi2],    'k:',  'LineWidth', 1.2);
xlim([xlo xhi]); ylim([ylo2 yhi2]);
title('Juros BCE (i_t) - % a.a.');
xlabel('Trimestres'); ylabel('% a.a.');
legend('Historico','Baseline','Choque produtividade','SS juros 3%', ...
       'Inicio forecast','Location','northwest');
grid on; hold off;
print(21, 'fig_juros_prod.pdf', '-dpdf');
fprintf('Salvo: fig_juros_prod.pdf\n');

% == FIGURA 22: HIATO ==
vals = [x_hist; x_base; x_cond];
ylo3 = min(vals) - 0.1*abs(min(vals));
yhi3 = max(vals) + 0.1*abs(max(vals));

figure(22); clf; hold on;
plot(t_hist, x_hist,         'b-',  'LineWidth', 1.5);
plot(t_join, x_base,         'k--', 'LineWidth', 1.3);
plot(t_join, x_cond,         'r-',  'LineWidth', 2.0);
plot([xlo xhi], [0 0],       'g-.', 'LineWidth', 1.0);
plot([xv  xv],  [ylo3 yhi3], 'k:',  'LineWidth', 1.2);
xlim([xlo xhi]); ylim([ylo3 yhi3]);
title('Hiato do produto (x_t)');
xlabel('Trimestres'); ylabel('desvio do SS');
legend('Historico','Baseline','Choque produtividade','SS = 0', ...
       'Inicio forecast','Location','northwest');
grid on; hold off;
print(22, 'fig_hiato_prod.pdf', '-dpdf');
fprintf('Salvo: fig_hiato_prod.pdf\n');

% -----------------------------------------------------------------------
% 5. TABELA
% -----------------------------------------------------------------------
fprintf('\n=================================================================\n');
fprintf('  BASELINE vs CENARIO CHOQUE DE PRODUTIVIDADE\n');
fprintf('  Magnitude: %.4f desvio(s)-padrao de prior de e_a (~%.5f std real estimado)\n', ...
        mag, std_e_a);
fprintf('=================================================================\n');
fprintf('  t  | pi_base  pi_cond   dpi  | i_base   i_cond    di   | x_base     x_cond      dx\n');
fprintf('  ---|-------------------------|-------------------------|-----------------------------\n');
for t = 1:T_fcst
    dpi = delta_pi(t) * 400;
    di  = delta_i(t)  * 400;
    dx  = delta_x(t);
    fprintf('  %2d | %7.3f  %7.3f  %+6.3f | %7.3f  %7.3f  %+6.3f | %9.5f  %9.5f  %+9.5f\n', ...
        t, pi_base_raw(t)*400, pi_cond_raw(t)*400, dpi, ...
           i_base_raw(t)*400,  i_cond_raw(t)*400,  di, ...
           x_base_raw(t),      x_cond_raw(t),      dx);
end
fprintf('\n  pi e i em %% a.a.  |  x em desvio do SS\n');
fprintf('=================================================================\n\n');
