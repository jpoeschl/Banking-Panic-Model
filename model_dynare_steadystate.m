function [ys,check] = model_dynare_steadystate( ys,exo )

global M_

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Extract parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

p = struct;
p.mu_Z      = exp(M_.params(8));

p.beta      = M_.params(2);
p.gamma     = M_.params(3);
p.sigma     = M_.params(15);
p.W         = M_.params(18);

p.eta_H     = M_.params(16);
p.sigma_S   = M_.params(6);
p.psi       = M_.params(10);
p.exoInc    = M_.params(17);
p.zeta_H    = M_.params(5);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Compute the steady state
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

K = 1;

handle = @(x) computeSteadyState(x,p);

x0 = [1 0.6 0.1]'*K;
x1 = fsolve(handle,x0);

[~,steady] = handle(x1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Bring the steady state into a format that dynare understands
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

ys(1) = steady.C_H;
ys(2) = steady.D;
ys(3) = steady.phi_S;
ys(4) = p.psi*steady.phi_S;
ys(5) = (steady.N_S - p.exoInc*steady.K)/(1-p.sigma_S);
ys(6) = steady.N_S;
ys(7) = steady.Q;
ys(8) = steady.R_D - 1;
ys(9) = p.mu_Z;
ys(10) = steady.K_H;
ys(11) = steady.K_S;
ys(12) = steady.Y;
ys(13) = steady.C_H^(-p.sigma);
ys(14) = 4*((steady.Q + p.mu_Z)/steady.Q - steady.R_D);
ys(15) = p.mu_Z;
ys(16) = 1;
ys(17) = (p.mu_Z + steady.Q)/steady.Q;
ys(18) = 1/p.beta;

check = 0;