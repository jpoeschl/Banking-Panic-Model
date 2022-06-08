% This file computes the steady state of the new model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear
addpath('./Smolyak_Anisotropic_JMMV_2014')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parameter Space
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

xLow    = 0.75;
xHigh   = 1.25;

parSpace = linspace(xLow,xHigh,100);
nPars = length(parSpace);

vec_D       = zeros(nPars,1);
vec_K_H     = zeros(nPars,1);
vec_K_S     = zeros(nPars,1);
vec_K       = zeros(nPars,1);
vec_phi_S   = zeros(nPars,1);
vec_C_H     = zeros(nPars,1);
vec_Y       = zeros(nPars,1);
vec_R_K_spread = zeros(nPars,1);
vec_R_D     = zeros(nPars,1);
vec_R_K     = zeros(nPars,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

p = setParams('with_runs');

p_baseline = p;

positiveK  = zeros(length(parSpace),1);
zeroK      = zeros(length(parSpace),1);

for ii = 1:length(parSpace)

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Steady State
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    K = ((1.064^0.25 - (1 - p.delta))/p.alpha/exp(p.mu_Z))^(1/(p.alpha-1));

    handle = @(x) computeSteadyState(x,p);

    x0 = [0.4 0.6 0.1]'*K;
    x1 = fsolve(handle,x0);

    [~,steady] = handle(x1);

    vec_D(ii)   = steady.D;
    vec_K_H(ii) = steady.K_H/steady.K;
    vec_K_S(ii) = steady.K_S/steady.K;
    vec_K(ii)   = steady.K;
    vec_phi_S(ii) = steady.phi_S;
    vec_C_H(ii) = steady.C_H;
    vec_Y(ii)   = steady.Y;
    vec_R_K_spread(ii) = steady.R_K^4 - steady.R_D^4;
    vec_R_D(ii) = steady.R_D;
    vec_R_K(ii) = steady.R_K;
end
% print(figureName,'-dpdf')