% ========================================================================
% ue_nk_choque_demanda.mod
% Modelo Novo-Keynesiano Minimo - Zona do Euro
% Choque de demanda - simulacao manual (compativel com Octave)
%
% MODIFICACAO: resposta monetaria suavizada via AR(1)
%   v_i_t = rho_v * v_i_{t-1} + e_i_t   (componente persistente do choque)
%   i_t   = regra_taylor + v_i_t          (v_i entra aditivamente na regra)
% ========================================================================

var x pi i v_i;
varexo e_x e_pi e_i;

parameters beta sigma kappa rho_i phi_pi phi_x rstar rho_v;

rstar  = 0.0025;
beta   = 1/(1+rstar);
sigma  = 1.2;
kappa  = 0.08;
phi_pi = 1.70;
phi_x  = 0.175;
rho_i  = 0.85;
rho_v  = 0.70;   % persistencia do choque monetario: 0 = branco, ~0.7-0.9 = suave

model(linear);
% IS curve
x  = x(+1) - (1/sigma)*( i - pi(+1) - rstar ) + e_x;
% Phillips curve
pi = beta*pi(+1) + kappa*x + e_pi;
% Regra de Taylor com suavizacao inercial + componente AR(1) do choque
i  = rho_i*i(-1) + (1-rho_i)*( rstar + phi_pi*pi + phi_x*x ) + v_i;
% Processo AR(1) do choque monetario
v_i = rho_v*v_i(-1) + e_i;
end;

shocks;
var e_x;  stderr 0.010;
var e_pi; stderr 0.0025;
var e_i;  stderr 0.002;
end;

steady;
check;

stoch_simul(order=1, irf=40, hp_filter=0, noprint);

varobs pi i x;

estimation(datafile='observables', mode_compute=0,
           smoother, forecast=40) x pi i;
