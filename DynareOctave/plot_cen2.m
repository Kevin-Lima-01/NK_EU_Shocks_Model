% ========================================================================
% plot_cen2.m
% Rodar APOS: dynare cen2_escalada_persistente
%
% CENARIO 2 - "Escalada Persistente"
%   Choque cost-push MAIOR: magnitude absoluta = 0.020 (8x stderr)
%   Duracao: 3 trimestres consecutivos (choques em t=1, t=2, t=3)
%
% Como funciona a construcao do forecast condicional:
%   oo_.irfs.pi_e_pi contem a resposta a 1 stderr de e_pi (= 0.0025).
%   Para aplicar um choque de tamanho M em unidades absolutas de e_pi,
%   multiplicamos as IRFs por (M / stderr_epi).
%   Para choques repetidos, superpomos as IRFs deslocadas no tempo.
%   O forecast baseline (oo_.forecast) nao tem nenhum choque — e apenas a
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
% -----------------------------------------------------------------------
irf_pi = oo_.irfs.pi_e_pi(:);
irf_i  = oo_.irfs.i_e_pi(:);
irf_x  = oo_.irfs.x_e_pi(:);
H_irf  = length(irf_pi);

% -----------------------------------------------------------------------
% CENARIO 2: 3 choques consecutivos, magnitude absoluta = 0.020 cada
%   Fator de escala = M / stderr_epi = 0.020 / 0.0025 = 8.0
%   Superposicao: delta(t) = sum_{s=1}^{3} escala * IRF(t - s + 1)
%                            para cada s tal que t >= s
% -----------------------------------------------------------------------
M2         = 0.040;              % magnitude absoluta do choque em e_pi cada (aumentado p/ efeito visivel em x)
escala2    = M2 / stderr_epi;    % = 16.0
n_choques2 = 3;                  % choques em t=1, t=2 e t=3

delta_pi = zeros(T_fcst, 1);
delta_i  = zeros(T_fcst, 1);
delta_x  = zeros(T_fcst, 1);

for t_shock = 1 : n_choques2
    for t = t_shock : min(T_fcst, t_shock + H_irf - 1)
        idx = t - t_shock + 1;
        delta_pi(t) = delta_pi(t) + escala2 * irf_pi(idx);
        delta_i(t)  = delta_i(t)  + escala2 * irf_i(idx);
        delta_x(t)  = delta_x(t)  + escala2 * irf_x(idx);
    end
end

pi_cond_raw = pi_base_raw + delta_pi;
i_cond_raw  = i_base_raw  + delta_i;
x_cond_raw  = x_base_raw  + delta_x;

pi_cond = [pi_hist(end); pi_cond_raw];
i_cond  = [i_hist(end);  i_cond_raw];
x_cond  = [x_hist(end);  x_cond_raw];

% -----------------------------------------------------------------------
% Verificacao: delta(1), delta(2), delta(3) devem ser OS MAIORES valores
% (acumulacao de choques); a partir de t=4 o delta comeca a decair
% -----------------------------------------------------------------------
fprintf('\n=================================================================\n');
fprintf('  CENARIO 2 - Escalada Persistente\n');
fprintf('  M=%.4f | escala=%.2fx | n_choques=%d\n', M2, escala2, n_choques2);
fprintf('  T_hist=%d  T_fcst=%d  H_irf=%d\n', T_hist, T_fcst, H_irf);
fprintf('=================================================================\n');
fprintf('  t | Baseline pi | Cen2 pi  | delta_pi | delta_i  | delta_x\n');
fprintf('    |  (%% a.a.)   | (%% a.a.) | (p.p.a.a)| (p.p.a.a)|  (SS)  \n');
fprintf('  --|-------------|----------|----------|----------|--------\n');
for t = 1:T_fcst
    fprintf('  %2d|   %7.4f   | %7.4f  | %+7.4f  | %+7.4f  | %+8.5f\n', t, ...
        pi_base_raw(t)*400, pi_cond_raw(t)*400, ...
        delta_pi(t)*400, delta_i(t)*400, delta_x(t));
end
fprintf('\n  ** delta_pi deve crescer em t=1,2,3 (acumulacao) e decair apos t=3 **\n\n');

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
cor_cen  = [0.82 0.10 0.10];   % vermelho
cor_ref  = [0.10 0.60 0.20];

% =====================================================================
% FIGURA 20 — INFLACAO
% =====================================================================
[ylo, yhi] = ylimits(pi_hist*400, pi_base*400, pi_cond*400);
figure(20); clf; hold on;
  plot(t_hist, pi_hist*400,  '-',  'Color', cor_hist, 'LineWidth', 1.8, 'DisplayName', 'Historico');
  plot(t_join, pi_base*400,  '--', 'Color', cor_base, 'LineWidth', 1.8, 'DisplayName', 'Baseline (sem choque)');
  plot(t_join, pi_cond*400,  '-',  'Color', cor_cen,  'LineWidth', 2.5, 'DisplayName', sprintf('Cen.2: %d choques, %.0fx std', n_choques2, escala2));
  plot([xlo xhi], [pi_target*400 pi_target*400], '-.', 'Color', cor_ref, 'LineWidth', 1.1, 'DisplayName', 'Meta BCE 2%');
  plot([xv xv], [ylo yhi], ':k', 'LineWidth', 1.3, 'DisplayName', 'Inicio forecast');
xlim([xlo xhi]); ylim([ylo yhi]);
title('CEN.2 - Escalada Persistente | Inflacao (\pi_t) % a.a.', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Trimestres'); ylabel('% a.a.');
legend('Location', 'northeast'); grid on; box on; hold off;
print(20, 'fig_cen2_inflacao.pdf', '-dpdf');
fprintf('Salvo: fig_cen2_inflacao.pdf\n');

% =====================================================================
% FIGURA 21 — JUROS BCE
% =====================================================================
[ylo, yhi] = ylimits(i_hist*400, i_base*400, i_cond*400);
figure(21); clf; hold on;
  plot(t_hist, i_hist*400,  '-',  'Color', cor_hist, 'LineWidth', 1.8, 'DisplayName', 'Historico');
  plot(t_join, i_base*400,  '--', 'Color', cor_base, 'LineWidth', 1.8, 'DisplayName', 'Baseline (sem choque)');
  plot(t_join, i_cond*400,  '-',  'Color', cor_cen,  'LineWidth', 2.5, 'DisplayName', sprintf('Cen.2: %d choques, %.0fx std', n_choques2, escala2));
  plot([xlo xhi], [i_ss*400 i_ss*400], '-.', 'Color', cor_ref, 'LineWidth', 1.1, 'DisplayName', 'SS Juros 3%');
  plot([xv xv], [ylo yhi], ':k', 'LineWidth', 1.3, 'DisplayName', 'Inicio forecast');
xlim([xlo xhi]); ylim([ylo yhi]);
title('CEN.2 - Escalada Persistente | Juros BCE (i_t) % a.a.', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Trimestres'); ylabel('% a.a.');
legend('Location', 'northeast'); grid on; box on; hold off;
print(21, 'fig_cen2_juros.pdf', '-dpdf');
fprintf('Salvo: fig_cen2_juros.pdf\n');

% =====================================================================
% FIGURA 22 — HIATO DO PRODUTO
% =====================================================================
[ylo, yhi] = ylimits(x_hist, x_base, x_cond);
figure(22); clf; hold on;
  plot(t_hist, x_hist,  '-',  'Color', cor_hist, 'LineWidth', 1.8, 'DisplayName', 'Historico');
  plot(t_join, x_base,  '--', 'Color', cor_base, 'LineWidth', 1.8, 'DisplayName', 'Baseline (sem choque)');
  plot(t_join, x_cond,  '-',  'Color', cor_cen,  'LineWidth', 2.5, 'DisplayName', sprintf('Cen.2: %d choques, %.0fx std', n_choques2, escala2));
  plot([xlo xhi], [0 0], '-.', 'Color', cor_ref, 'LineWidth', 1.1, 'DisplayName', 'SS = 0');
  plot([xv xv], [ylo yhi], ':k', 'LineWidth', 1.3, 'DisplayName', 'Inicio forecast');
xlim([xlo xhi]); ylim([ylo yhi]);
title('CEN.2 - Escalada Persistente | Hiato do Produto (x_t)', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Trimestres'); ylabel('Desvio do SS');
legend('Location', 'northeast'); grid on; box on; hold off;
print(22, 'fig_cen2_hiato.pdf', '-dpdf');
fprintf('Salvo: fig_cen2_hiato.pdf\n');

% =====================================================================
% FIGURA 23 — HIATO DO PRODUTO (ZOOM: apenas janela do forecast)
% =====================================================================
[yloz, yhiz] = ylimits(x_base, x_cond);
figure(23); clf; hold on;
  plot(t_join, x_base,  '--', 'Color', cor_base, 'LineWidth', 1.8, 'DisplayName', 'Baseline (sem choque)');
  plot(t_join, x_cond,  '-',  'Color', cor_cen,  'LineWidth', 2.5, 'DisplayName', sprintf('Cen.2: %d choques, %.0fx std', n_choques2, escala2));
  plot([t_join(1) t_join(end)], [0 0], '-.', 'Color', cor_ref, 'LineWidth', 1.1, 'DisplayName', 'SS = 0');
xlim([t_join(1) t_join(end)]); ylim([yloz yhiz]);
title('CEN.2 - Hiato do Produto (x_t) | ZOOM forecast', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Trimestres'); ylabel('Desvio do SS');
legend('Location', 'best'); grid on; box on; hold off;
print(23, 'fig_cen2_hiato_zoom.pdf', '-dpdf');
fprintf('Salvo: fig_cen2_hiato_zoom.pdf\n');

fprintf('\nCENARIO 2 concluido. 4 figuras salvas.\n\n');
