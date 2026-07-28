% ========================================================================
% ue_nk_choque_produtividade.mod
% Modelo Novo-Keynesiano Minimo - Zona do Euro
% Choque de produtividade (oferta) - simulacao manual (compativel com Octave)
%
% Modificacoes em relacao a ue_nk_choque_demanda.mod:
%   - Adicionada variavel de produtividade "a" (AR(1) exogena)
%   - Curva de Phillips reescrita em termos do custo marginal: mc = x - a
%     (choque positivo de produtividade reduz custo marginal => deflaciona)
%   - Curva IS inalterada (produtividade nao entra diretamente em x,
%     pois x ja eh definido como hiato em relacao ao produto potencial)
%   - Novo choque exogeno e_a (produtividade), com persistencia rho_a
% ========================================================================

var x pi i a;
varexo e_x e_pi e_i e_a;

parameters beta sigma kappa rho_i phi_pi phi_x rstar rho_a;

rstar  = 0.0025;
beta   = 1/(1+rstar);
sigma  = 1.2;
kappa  = 0.08;
phi_pi = 1.70;
phi_x  = 0.175;
rho_i  = 0.85;
rho_a  = 0.90;     % persistencia do choque de produtividade

model(linear);
x  = x(+1) - (1/sigma)*( i - pi(+1) - rstar ) + e_x;
pi = beta*pi(+1) + kappa*( x - a ) + e_pi;
i  = rho_i*i(-1) + (1-rho_i)*( rstar + phi_pi*pi + phi_x*x ) + e_i;
a  = rho_a*a(-1) + e_a;
end;

shocks;
var e_x;  stderr 0.010;
var e_pi; stderr 0.0025;
var e_i;  stderr 0.002;
var e_a;  stderr 0.010;
end;

steady;
check;

stoch_simul(order=1, irf=40, hp_filter=0, noprint);

varobs pi i x;

estimation(datafile='observables', mode_compute=0,
           smoother, forecast=40) x pi i;
