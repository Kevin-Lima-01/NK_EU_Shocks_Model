% ========================================================================
% plot_cen1.m
% Rodar APOS: dynare cen1_tensao_inicial
%
% CENARIO 1 - "Tensao Inicial"
%   Choque cost-push BRANDO: magnitude absoluta = 0.005 (2x stderr)
%   Duracao: 1 unico trimestre
%
% Como funciona a construcao do forecast condicional:
%   oo_.irfs.pi_e_pi contem a resposta a 1 stderr de e_pi (= 0.0025).
%   Para aplicar um choque de tamanho M em unidades absolutas de e_pi,
%   multiplicamos as IRFs por (M / stderr_epi).
%   O forecast condicional = baseline + delta acumulado das IRFs.
%   O baseline (oo_.forecast) nao tem nenhum choque — e apenas a
%   projecao a partir do estado suavizado. Todo o desvio vem daqui.
% ========================================================================

pi_target  = 0.005;    % meta 2% a.a. (trimestral)
i_ss       = 0.0075;   % juros SS 3% a.a. (trimestral)
stderr_epi = 0.0025;   % stderr de e_pi calibrado no .mod

% -----------------------------------------------------------------------
% 1. HISTORICO
% -----------------------------------------------------------------------
pi_hist = oo_.SmoothedVariables.pi(:) + pi_target;
i_hist  = oo_.SmoothedVariables.i(:)  + i_ss;
x_hist  = oo_.SmoothedVariables.x(:);
T_hist  = length(pi_hist);

% -----------------------------------------------------------------------
% 2. BASELINE — forecast sem nenhum choque adicional
% -----------------------------------------------------------------------
pi_base_raw = oo_.forecast.Mean.pi(:) + pi_target;
i_base_raw  = oo_.forecast.Mean.i(:)  + i_ss;
x_base_raw  = oo_.forecast.Mean.x(:);
T_fcst = length(pi_base_raw);

t_hist = (1 : T_hist)';
t_fcst = (T_hist+1 : T_hist+T_fcst)';
t_join = [T_hist; t_fcst];

pi_base = [pi_hist(end); pi_base_raw];
i_base  = [i_hist(end);  i_base_raw];
x_base  = [x_hist(end);  x_base_raw];

% -----------------------------------------------------------------------
% 3. IRFs normalizadas para 1 stderr de e_pi
%    Escala: cada unidade de irf_pi corresponde ao impacto de 1 stderr_epi
% -----------------------------------------------------------------------
irf_pi = oo_.irfs.pi_e_pi(:);
irf_i  = oo_.irfs.i_e_pi(:);
irf_x  = oo_.irfs.x_e_pi(:);
H_irf  = length(irf_pi);

% -----------------------------------------------------------------------
% CENARIO 1: 1 choque em t=1, magnitude absoluta = 0.005
%   Fator de escala = M / stderr_epi = 0.005 / 0.0025 = 2.0
%   Isso significa: choque de 2 desvios-padrao no primeiro trimestre
% -----------------------------------------------------------------------
M1         = 0.010;              % magnitude absoluta do choque em e_pi (aumentado p/ efeito visivel em x)
escala1    = M1 / stderr_epi;    % = 4.0  (fator multiplicador sobre as IRFs)
n_choques1 = 1;                  % choque unico — sem repeticao

delta_pi = zeros(T_fcst, 1);
delta_i  = zeros(T_fcst, 1);
delta_x  = zeros(T_fcst, 1);

for t_shock = 1 : n_choques1
    for t = t_shock : min(T_fcst, t_shock + H_irf - 1)
        idx = t - t_shock + 1;
        delta_pi(t) = delta_pi(t) + escala1 * irf_pi(idx);
        delta_i(t)  = delta_i(t)  + escala1 * irf_i(idx);
        delta_x(t)  = delta_x(t)  + escala1 * irf_x(idx);
    end
end

pi_cond_raw = pi_base_raw + delta_pi;
i_cond_raw  = i_base_raw  + delta_i;
x_cond_raw  = x_base_raw  + delta_x;

pi_cond = [pi_hist(end); pi_cond_raw];
i_cond  = [i_hist(end);  i_cond_raw];
x_cond  = [x_hist(end);  x_cond_raw];

% -----------------------------------------------------------------------
% Verificacao: delta deve ser DIFERENTE de zero em t=1..H_irf
% -----------------------------------------------------------------------
fprintf('\n=================================================================\n');
fprintf('  CENARIO 1 - Tensao Inicial\n');
fprintf('  M=%.4f | escala=%.2fx | n_choques=%d\n', M1, escala1, n_choques1);
fprintf('  T_hist=%d  T_fcst=%d  H_irf=%d\n', T_hist, T_fcst, H_irf);
fprintf('=================================================================\n');
fprintf('  t | Baseline pi | Cen1 pi  | delta_pi | delta_i  | delta_x\n');
fprintf('    |  (%% a.a.)   | (%% a.a.) | (p.p.a.a)| (p.p.a.a)|  (SS)  \n');
fprintf('  --|-------------|----------|----------|----------|--------\n');
for t = 1:T_fcst
    fprintf('  %2d|   %7.4f   | %7.4f  | %+7.4f  | %+7.4f  | %+8.5f\n', t, ...
        pi_base_raw(t)*400, pi_cond_raw(t)*400, ...
        delta_pi(t)*400, delta_i(t)*400, delta_x(t));
end
fprintf('\n  ** Se delta_pi(1) = 0, ha problema na leitura das IRFs **\n\n');

% -----------------------------------------------------------------------
% Funcao auxiliar de limites Y
% -----------------------------------------------------------------------
function [ylo, yhi] = ylimits(varargin)
    all_vals = [];
    for k = 1:nargin
        all_vals = [all_vals; varargin{k}(:)];
    end
    mn = min(all_vals); mx = max(all_vals);
    span = mx - mn;
    if span < 1e-10; span = abs(mn)*0.2 + 0.01; end
    ylo = mn - 0.15*span;
    yhi = mx + 0.15*span;
end

% -----------------------------------------------------------------------
% Cores
% -----------------------------------------------------------------------
xlo = 1; xhi = t_fcst(end); xv = T_hist + 0.5;

cor_hist = [0.18 0.36 0.72];
cor_base = [0.45 0.45 0.45];
cor_cen  = [0.85 0.45 0.05];   % laranja
cor_ref  = [0.10 0.60 0.20];

% =====================================================================
% FIGURA 10 — INFLACAO
% =====================================================================
[ylo, yhi] = ylimits(pi_hist*400, pi_base*400, pi_cond*400);
figure(10); clf; hold on;
  plot(t_hist, pi_hist*400,  '-',  'Color', cor_hist, 'LineWidth', 1.8, 'DisplayName', 'Historico');
  plot(t_join, pi_base*400,  '--', 'Color', cor_base, 'LineWidth', 1.8, 'DisplayName', 'Baseline (sem choque)');
  plot(t_join, pi_cond*400,  '-',  'Color', cor_cen,  'LineWidth', 2.5, 'DisplayName', sprintf('Cen.1: 1 choque, %.0fx std', escala1));
  plot([xlo xhi], [pi_target*400 pi_target*400], '-.', 'Color', cor_ref, 'LineWidth', 1.1, 'DisplayName', 'Meta BCE 2%');
  plot([xv xv], [ylo yhi], ':k', 'LineWidth', 1.3, 'DisplayName', 'Inicio forecast');
xlim([xlo xhi]); ylim([ylo yhi]);
title('CEN.1 - Tensao Inicial | Inflacao (\pi_t) % a.a.', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Trimestres'); ylabel('% a.a.');
legend('Location', 'northeast'); grid on; box on; hold off;
print(10, 'fig_cen1_inflacao.pdf', '-dpdf');
fprintf('Salvo: fig_cen1_inflacao.pdf\n');

% =====================================================================
% FIGURA 11 — JUROS BCE
% =====================================================================
[ylo, yhi] = ylimits(i_hist*400, i_base*400, i_cond*400);
figure(11); clf; hold on;
  plot(t_hist, i_hist*400,  '-',  'Color', cor_hist, 'LineWidth', 1.8, 'DisplayName', 'Historico');
  plot(t_join, i_base*400,  '--', 'Color', cor_base, 'LineWidth', 1.8, 'DisplayName', 'Baseline (sem choque)');
  plot(t_join, i_cond*400,  '-',  'Color', cor_cen,  'LineWidth', 2.5, 'DisplayName', sprintf('Cen.1: 1 choque, %.0fx std', escala1));
  plot([xlo xhi], [i_ss*400 i_ss*400], '-.', 'Color', cor_ref, 'LineWidth', 1.1, 'DisplayName', 'SS Juros 3%');
  plot([xv xv], [ylo yhi], ':k', 'LineWidth', 1.3, 'DisplayName', 'Inicio forecast');
xlim([xlo xhi]); ylim([ylo yhi]);
title('CEN.1 - Tensao Inicial | Juros BCE (i_t) % a.a.', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Trimestres'); ylabel('% a.a.');
legend('Location', 'northeast'); grid on; box on; hold off;
print(11, 'fig_cen1_juros.pdf', '-dpdf');
fprintf('Salvo: fig_cen1_juros.pdf\n');

% =====================================================================
% FIGURA 12 — HIATO DO PRODUTO
% =====================================================================
[ylo, yhi] = ylimits(x_hist, x_base, x_cond);
figure(12); clf; hold on;
  plot(t_hist, x_hist,  '-',  'Color', cor_hist, 'LineWidth', 1.8, 'DisplayName', 'Historico');
  plot(t_join, x_base,  '--', 'Color', cor_base, 'LineWidth', 1.8, 'DisplayName', 'Baseline (sem choque)');
  plot(t_join, x_cond,  '-',  'Color', cor_cen,  'LineWidth', 2.5, 'DisplayName', sprintf('Cen.1: 1 choque, %.0fx std', escala1));
  plot([xlo xhi], [0 0], '-.', 'Color', cor_ref, 'LineWidth', 1.1, 'DisplayName', 'SS = 0');
  plot([xv xv], [ylo yhi], ':k', 'LineWidth', 1.3, 'DisplayName', 'Inicio forecast');
xlim([xlo xhi]); ylim([ylo yhi]);
title('CEN.1 - Tensao Inicial | Hiato do Produto (x_t)', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Trimestres'); ylabel('Desvio do SS');
legend('Location', 'northeast'); grid on; box on; hold off;
print(12, 'fig_cen1_hiato.pdf', '-dpdf');
fprintf('Salvo: fig_cen1_hiato.pdf\n');

% =====================================================================
% FIGURA 13 — HIATO DO PRODUTO (ZOOM: apenas janela do forecast)
%   Mesmos dados de x_base/x_cond, mas com eixo Y ajustado so' ao
%   desvio do forecast (sem o range historico, que e' muito maior e
%   "esconde" visualmente o efeito do choque sobre x).
% =====================================================================
[yloz, yhiz] = ylimits(x_base, x_cond);
figure(13); clf; hold on;
  plot(t_join, x_base,  '--', 'Color', cor_base, 'LineWidth', 1.8, 'DisplayName', 'Baseline (sem choque)');
  plot(t_join, x_cond,  '-',  'Color', cor_cen,  'LineWidth', 2.5, 'DisplayName', sprintf('Cen.1: 1 choque, %.0fx std', escala1));
  plot([t_join(1) t_join(end)], [0 0], '-.', 'Color', cor_ref, 'LineWidth', 1.1, 'DisplayName', 'SS = 0');
xlim([t_join(1) t_join(end)]); ylim([yloz yhiz]);
title('CEN.1 - Hiato do Produto (x_t) | ZOOM forecast', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Trimestres'); ylabel('Desvio do SS');
legend('Location', 'best'); grid on; box on; hold off;
print(13, 'fig_cen1_hiato_zoom.pdf', '-dpdf');
fprintf('Salvo: fig_cen1_hiato_zoom.pdf\n');

fprintf('\nCENARIO 1 concluido. 4 figuras salvas.\n\n');
