% ========================================================================
% cen1_tensao_inicial.mod
% Modelo Novo-Keynesiano - Zona do Euro
% CENARIO 1: Choque de custo (cost-push) BRANDO e CURTO
%
% O .mod e identico ao baseline — toda a diferenca entre cenarios
% e construida em plot_cen1.m via superposicao de IRFs.
%
% Rodar: dynare cen1_tensao_inicial
% Depois: plot_cen1
% ========================================================================

var x pi i;
varexo e_x e_pi e_i;

parameters beta sigma kappa rho_i phi_pi phi_x rstar;

rstar  = 0.0025;
beta   = 1/(1+rstar);
sigma  = 1.2;
kappa  = 0.08;
phi_pi = 1.70;
phi_x  = 0.175;
rho_i  = 0.85;

model(linear);
x  = x(+1) - (1/sigma)*( i - pi(+1) - rstar ) + e_x;
pi = beta*pi(+1) + kappa*x + e_pi;
i  = rho_i*i(-1) + (1-rho_i)*( rstar + phi_pi*pi + phi_x*x ) + e_i;
end;

shocks;
var e_x;  stderr 0.010;
var e_pi; stderr 0.0025;
var e_i;  stderr 0.002;
end;

steady;
check;

% irf=40: horizonte estendido para acompanhar melhor a dinamica e
% manter consistencia com os demais cenarios (demanda/monetario/produtividade)
stoch_simul(order=1, irf=40, hp_filter=0, noprint);

varobs pi i x;

estimation(datafile='observables', mode_compute=0,
           smoother, forecast=40) x pi i;
