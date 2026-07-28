% ========================================================================
% pos_processamento.m  -  rodar APOS: dynare ue_nk_choque_demanda
% Compativel com Octave - figuras numeradas explicitamente
%
% MODIFICACAO: resposta monetaria suavizada via AR(1) (v_i)
%   - v_i entra no modelo como estado; IRFs de i passam por v_i
%   - Ciclo economico mais suave tanto no forecast quanto nas IRFs
% ========================================================================

pi_target = 0.005;   % 2% a.a. em trimestral
i_ss      = 0.0075;  % 3% a.a. em trimestral

% -----------------------------------------------------------------------
% 1. HISTORICO (variáveis suavizadas pela estimação)
% -----------------------------------------------------------------------
pi_hist  = oo_.SmoothedVariables.pi(:)  + pi_target;
i_hist   = oo_.SmoothedVariables.i(:)   + i_ss;
x_hist   = oo_.SmoothedVariables.x(:);
vi_hist  = oo_.SmoothedVariables.v_i(:);   % componente AR(1) do choque monetario
T_hist   = length(pi_hist);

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

% Vetores para plotagem: junta último ponto histórico + forecast
t_join   = [T_hist;       t_fcst];
pi_base  = [pi_hist(end); pi_base_raw];
i_base   = [i_hist(end);  i_base_raw];
x_base   = [x_hist(end);  x_base_raw];

% -----------------------------------------------------------------------
% 3. CHOQUE DE DEMANDA via IRFs — com resposta monetaria suavizada
%
%    IRFs disponiveis apos a modificacao do .mod:
%      x_e_x, pi_e_x, i_e_x, v_i_e_x  <- choque de demanda
%      x_e_i, pi_e_i, i_e_i, v_i_e_i  <- choque monetario (agora via v_i AR1)
%
%    A suavizacao ocorre porque v_i propaga e_i com decaimento rho_v,
%    fazendo i responder de forma gradual ao inves de um impulso branco.
% -----------------------------------------------------------------------
irf_x    = oo_.irfs.x_e_x(:);     % resposta de x  a e_x
irf_pi   = oo_.irfs.pi_e_x(:);    % resposta de pi a e_x
irf_i    = oo_.irfs.i_e_x(:);     % resposta de i  a e_x (ja suavizada via v_i)
irf_vi   = oo_.irfs.v_i_e_x(:);   % resposta de v_i a e_x (util para diagnostico)
H_irf    = length(irf_x);         % horizonte das IRFs (20)

% Magnitude: choque de demanda expresso em termos do tamanho REAL dos
% choques e_x estimados pelo smoother na amostra historica (nao o stderr
% de prior do .mod, que e' so 0.010 e gera uma resposta minuscula/invisivel
% comparada a volatilidade observada de x).
%
% mag = (desvio-padrao do e_x estimado historicamente) / (stderr de prior)
% Isso reescala a IRF (que vem para 1 stderr de prior) para representar
% um choque de demanda do tamanho que de fato ocorreu na amostra.
std_x       = std(x_hist);           % apenas diagnostico
e_x_hist    = oo_.SmoothedShocks.e_x(:);
std_e_x     = std(e_x_hist);
stderr_e_x  = 0.010;                 % deve coincidir com 'stderr' de e_x no .mod
mag         = std_e_x / stderr_e_x;

% Acumula desvios sobre o baseline
delta_x  = zeros(T_fcst, 1);
delta_pi = zeros(T_fcst, 1);
delta_i  = zeros(T_fcst, 1);
delta_vi = zeros(T_fcst, 1);

for t = 1 : min(T_fcst, H_irf)
    delta_x(t)  = mag * irf_x(t);
    delta_pi(t) = mag * irf_pi(t);
    delta_i(t)  = mag * irf_i(t);
    delta_vi(t) = mag * irf_vi(t);
end

% Cenario com choque
pi_cond_raw = pi_base_raw + delta_pi;
i_cond_raw  = i_base_raw  + delta_i;
x_cond_raw  = x_base_raw  + delta_x;

% Vetores para plotagem
pi_cond = [pi_hist(end); pi_cond_raw];
i_cond  = [i_hist(end);  i_cond_raw];
x_cond  = [x_hist(end);  x_cond_raw];

% -----------------------------------------------------------------------
% Verificacao
% -----------------------------------------------------------------------
fprintf('\n--- Verificacao ---\n');
fprintf('std(x_hist)   = %.5f  (apenas diagnostico, nao usado na magnitude)\n', std_x);
fprintf('std(e_x_hist) = %.5f  (desvio-padrao dos choques e_x estimados)\n', std_e_x);
fprintf('irf_x(1)      = %.5f\n', irf_x(1));
fprintf('magnitude     = %.4f  (em desvios-padrao de prior de e_x)\n', mag);
fprintf('delta_x(t=1)  = %.5f\n', delta_x(1));
fprintf('delta_x(t=2)  = %.5f\n', delta_x(2));
fprintf('delta_pi(t=1) = %.5f\n', delta_pi(1));
fprintf('delta_i(t=1)  = %.5f  (suavizado via v_i AR1)\n', delta_i(1));
fprintf('delta_vi(t=1) = %.5f\n', delta_vi(1));

% Diagnostico: compara pico e decaimento de i com e sem suavizacao
[peak_i, t_peak] = max(abs(delta_i));
fprintf('\n--- Suavizacao monetaria ---\n');
fprintf('Pico da resposta de i: %.5f no trimestre %d\n', peak_i, t_peak);
fprintf('Decaimento i(t=1->2): %.5f -> %.5f\n', delta_i(1), delta_i(2));

% -----------------------------------------------------------------------
% 4. GRAFICOS
% -----------------------------------------------------------------------
xlo = 1;
xhi = t_fcst(end);
xv  = T_hist + 0.5;

% Funcao auxiliar: banda de incerteza suavizada em torno do cenario condicional
% (proporcional ao std do historico, decai com rho_v^t)
rho_v_val = 0.70;   % deve coincidir com rho_v no .mod
band_i = zeros(T_fcst+1, 1);
for t = 1:T_fcst
    band_i(t+1) = 0.5 * std(i_hist) * rho_v_val^(t-1);
end

% == FIGURA 10: INFLACAO ==
vals = [pi_hist*400; pi_base*400; pi_cond*400];
ylo1 = min(vals) - 0.1*abs(min(vals));
yhi1 = max(vals) + 0.1*abs(max(vals));

figure(10); clf; hold on;
plot(t_hist, pi_hist*400,           'b-',  'LineWidth', 1.5);
plot(t_join, pi_base*400,           'k--', 'LineWidth', 1.3);
plot(t_join, pi_cond*400,           'r-',  'LineWidth', 2.0);
plot([xlo xhi], [pi_target*400 pi_target*400], 'g-.', 'LineWidth', 1.0);
plot([xv  xv],  [ylo1 yhi1],        'k:',  'LineWidth', 1.2);
xlim([xlo xhi]); ylim([ylo1 yhi1]);
title('Inflacao (\pi_t) - % a.a.');
xlabel('Trimestres'); ylabel('% a.a.');
legend('Historico','Baseline','Choque demanda (resp. monetaria AR1)','Meta BCE 2%', ...
       'Inicio forecast','Location','northwest');
grid on; hold off;
print(10, 'fig_inflacao.pdf', '-dpdf');
fprintf('Salvo: fig_inflacao.pdf\n');

% == FIGURA 11: JUROS (com banda de suavizacao) ==
vals = [i_hist*400; i_base*400; i_cond*400];
ylo2 = min(vals) - 0.1*abs(min(vals));
yhi2 = max(vals) + 0.1*abs(max(vals));

i_cond_400 = i_cond * 400;
band_400   = band_i * 400;

figure(11); clf; hold on;
% Banda de incerteza em torno da resposta monetaria suavizada
fill([t_join; flipud(t_join)], ...
     [i_cond_400 - band_400; flipud(i_cond_400 + band_400)], ...
     [0.8 0.85 1.0], 'EdgeColor', 'none', 'FaceAlpha', 0.35);
plot(t_hist, i_hist*400,         'b-',  'LineWidth', 1.5);
plot(t_join, i_base*400,         'k--', 'LineWidth', 1.3);
plot(t_join, i_cond_400,         'r-',  'LineWidth', 2.0);
plot([xlo xhi], [i_ss*400 i_ss*400], 'g-.', 'LineWidth', 1.0);
plot([xv  xv],  [ylo2 yhi2],    'k:',  'LineWidth', 1.2);
xlim([xlo xhi]); ylim([ylo2 yhi2]);
title('Juros BCE (i_t) - % a.a.  |  Resposta monetaria suavizada (AR1)');
xlabel('Trimestres'); ylabel('% a.a.');
legend('Banda AR1','Historico','Baseline','Choque demanda','SS juros 3%', ...
       'Inicio forecast','Location','northwest');
grid on; hold off;
print(11, 'fig_juros.pdf', '-dpdf');
fprintf('Salvo: fig_juros.pdf\n');

% == FIGURA 12: HIATO ==
vals = [x_hist; x_base; x_cond];
ylo3 = min(vals) - 0.1*abs(min(vals));
yhi3 = max(vals) + 0.1*abs(max(vals));

figure(12); clf; hold on;
plot(t_hist, x_hist,         'b-',  'LineWidth', 1.5);
plot(t_join, x_base,         'k--', 'LineWidth', 1.3);
plot(t_join, x_cond,         'r-',  'LineWidth', 2.0);
plot([xlo xhi], [0 0],       'g-.', 'LineWidth', 1.0);
plot([xv  xv],  [ylo3 yhi3], 'k:',  'LineWidth', 1.2);
xlim([xlo xhi]); ylim([ylo3 yhi3]);
title('Hiato do produto (x_t)');
xlabel('Trimestres'); ylabel('desvio do SS');
legend('Historico','Baseline','Choque demanda (resp. monetaria AR1)','SS = 0', ...
       'Inicio forecast','Location','northwest');
grid on; hold off;
print(12, 'fig_hiato.pdf', '-dpdf');
fprintf('Salvo: fig_hiato.pdf\n');

% == FIGURA 13: v_i — componente AR(1) do choque monetario (NOVO) ==
figure(13); clf; hold on;
plot(t_hist, vi_hist,          'b-',  'LineWidth', 1.5);
plot(t_join, [vi_hist(end); delta_vi], 'r-', 'LineWidth', 2.0);
plot([xlo xhi], [0 0],         'g-.', 'LineWidth', 1.0);
plot([xv  xv],  [min(vi_hist)-0.001 max(vi_hist)+0.001], 'k:', 'LineWidth', 1.2);
xlim([xlo xhi]);
title('Componente AR(1) do choque monetario (v_i)');
xlabel('Trimestres'); ylabel('desvio do SS');
legend('Historico v_i','Resp. condicional v_i','SS = 0','Inicio forecast', ...
       'Location','northwest');
grid on; hold off;
print(13, 'fig_vi_ar1.pdf', '-dpdf');
fprintf('Salvo: fig_vi_ar1.pdf\n');

% -----------------------------------------------------------------------
% 5. TABELA
% -----------------------------------------------------------------------
fprintf('\n=================================================================\n');
fprintf('  BASELINE vs CENARIO CHOQUE DE DEMANDA\n');
fprintf('  Magnitude: %.4f desvio(s)-padrao de prior de e_x (~%.5f std real estimado)\n', mag, std_e_x);
fprintf('  Resposta monetaria suavizada via AR(1) com rho_v = %.2f\n', rho_v_val);
fprintf('=================================================================\n');
fprintf('  t  | pi_base  pi_cond   dpi  | i_base   i_cond    di   | x_base     x_cond      dx       | dv_i\n');
fprintf('  ---|-------------------------|-------------------------|----------------------------------|----------\n');
for t = 1:T_fcst
    dpi = delta_pi(t) * 400;
    di  = delta_i(t)  * 400;
    dx  = delta_x(t);
    dvi = delta_vi(t);
    fprintf('  %2d | %7.3f  %7.3f  %+6.3f | %7.3f  %7.3f  %+6.3f | %9.5f  %9.5f  %+9.5f | %+9.5f\n', ...
        t, pi_base_raw(t)*400, pi_cond_raw(t)*400, dpi, ...
           i_base_raw(t)*400,  i_cond_raw(t)*400,  di, ...
           x_base_raw(t),      x_cond_raw(t),      dx, dvi);
end
fprintf('\n  pi e i em %% a.a.  |  x e v_i em desvio do SS\n');
fprintf('=================================================================\n\n');

