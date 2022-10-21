function [resid,steady] = computeSteadyState(x,p)

Q = x(1);
K_S = x(2);
N_S = x(3);

% Market Clearing
K = 1;
K_H = K - K_S;

% Returns
R_D     = 1/p.beta;
R_K     = p.mu_Z + Q;
R_K_H   = R_K/(Q + p.eta_H*(K_H-p.zeta_H));

% Bank
n_S     = (N_S - p.exoInc)/(1-p.sigma_S);
phi_S   = p.beta*p.sigma_S*n_S/(p.psi*(N_S-p.beta*(1-p.sigma_S)*n_S));
D       = (phi_S - 1)*N_S;

% Household
N_H = R_K*K_H + R_D*D + p.W;
Y = p.mu_Z*K + p.W + p.exoInc;
C_H = Y - p.eta_H/2*(K_H - p.zeta_H)^2 - p.sigma_S*n_S;

resid    = zeros(3,1);
resid(1) = p.beta*R_K_H - 1;
resid(2) = phi_S*N_S - Q*K_S;
resid(3) = N_S - (R_K*K_S - R_D*D)*(1-p.sigma_S) - p.exoInc;

% collect all steady state values in a struct array
steady          = struct;
steady.Q        = Q;
steady.Q_star   = 1;
steady.R_RF     = R_D;
steady.R_D      = R_D;
steady.R_K      = R_K;
steady.K_H      = K_H;
steady.K_S      = K_S;
steady.K        = K;
steady.D        = D;
steady.N_H      = N_H;
steady.N_S      = N_S;
steady.C_H      = C_H;
steady.phi_S    = phi_S;
steady.Y        = Y;
steady.recov    = (R_K*K_S)/(R_D*D);
steady.xi       = 1;
steady.V_S      = p.psi*phi_S*N_S;