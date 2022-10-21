function [foc_residual,add,expc] = FOC_run(p, choices, states, ...
    nextVals, nextVals_Run, nextStates_r2n, nextStates_r2r, Z_prob, steady, steady_stoch)
% HH_RB_SB_compute_residual_run computes the F.O.C. residuals in a run.

%--------------------------------------------------------------------------
% States
%--------------------------------------------------------------------------

if p.linear_Z == 0
    vec_Z                       = exp(states(1,1));
else
    vec_Z                       = states(1,1);
end

%--------------------------------------------------------------------------
% Choices
%--------------------------------------------------------------------------
C_H                     = choices(1);
Q                       = choices(2);

%--------------------------------------------------------------------------
% Next Period States, No Run
%--------------------------------------------------------------------------
N_S_prime   = nextStates_r2n(:,1)';

if p.linear_Z == 0
    Z_prime     = exp(nextStates_r2n(:,2)');
else
    Z_prime     = nextStates_r2n(:,2)';
end

n_S_prime   = (N_S_prime - p.exoInc)/(1-p.sigma_S);

%--------------------------------------------------------------------------
% Next Period Choices, No Run
%--------------------------------------------------------------------------
C_H_prime               = nextVals{1};
V_S_prime               = nextVals{2};
Q_prime                 = nextVals{3};
V_H_prime               = nextVals{4};
Y_prime                 = nextVals{5};

%--------------------------------------------------------------------------
% Next Period Choices, Run
%--------------------------------------------------------------------------
C_H_prime_star          = nextVals_Run{1};
V_S_prime_star          = nextVals_Run{2};
Q_prime_star            = nextVals_Run{3};
V_H_prime_star          = nextVals_Run{4};
Y_prime_star            = nextVals_Run{5};

%--------------------------------------------------------------------------
% Stochastic Discount Factor
%--------------------------------------------------------------------------

if p.gamma ~= 1
    Exp_V_H_prime = sum(Z_prob.*( ...
        (1-p.pi)*V_H_prime.^(1-p.gamma) + ...
        p.pi*V_H_prime_star.^(1-p.gamma))).^(1./(1-p.gamma));
else
    Exp_V_H_prime = sum(Z_prob.*( ...
        (1-p.pi)*V_H_prime + ...
        p.pi*V_H_prime_star));
end

util = @(C_H_prime,V_H_prime) ...
        p.beta*(C_H_prime/C_H).^(-p.sigma).* ...
        (V_H_prime./Exp_V_H_prime).^(p.sigma - p.gamma);

sdf = util(C_H_prime,V_H_prime);
sdf_star = util(C_H_prime_star,V_H_prime_star);

%--------------------------------------------------------------------------
% Output
%--------------------------------------------------------------------------
Y               = vec_Z*steady.K + (1 + vec_Z - p.mu_Z)*p.W;

%--------------------------------------------------------------------------
% Return on capital
%--------------------------------------------------------------------------
R_K_prime       = Z_prime + Q_prime;
R_K_prime_star  = Z_prime + Q_prime_star;

Exp_R_K_prime = sum(Z_prob.* ...
    ((1-p.pi).*R_K_prime + p.pi.*R_K_prime_star)) ...
    /Q;

%--------------------------------------------------------------------------
% VIX
%--------------------------------------------------------------------------
VIX = 100*sqrt( ...
                4*sum( ...
                        Z_prob.*p.pi.*(R_K_prime_star/Q - Exp_R_K_prime).^2 + ...
                        Z_prob.*(1-p.pi).*(R_K_prime/Q - Exp_R_K_prime).^2 ...
                    ) ...
                );

%--------------------------------------------------------------------------
% Conditional output distribution
%--------------------------------------------------------------------------

% Mean
Exp_Y_prime = sum(Z_prob.*((1-p.pi)*log(Y_prime) + p.pi*log(Y_prime_star)));

% Standard Deviation
Std_Y_prime = sqrt( ...
                sum( ...
                        Z_prob.*p.pi.*(log(Y_prime_star) - Exp_Y_prime).^2 + ...
                        Z_prob.*(1-p.pi).*(log(Y_prime) - Exp_Y_prime).^2 ...
                    ) ...
                );
            
% Median
Y_prime_vals = [Y_prime_star Y_prime];
Z_vals  = [p.pi*Z_prob (1-p.pi)*Z_prob];

[Y_prime_sorted,Y_prime_index] = sort(Y_prime_vals,'ascend');
Z_sorted = Z_vals(Y_prime_index);
cum_Z_sorted = cumsum(Z_sorted);

Median_Y_prime = max(Y_prime_sorted(cum_Z_sorted <= 0.5)); 

q05_Y_prime = max(Y_prime_sorted(cum_Z_sorted <= 0.05));

if isempty(q05_Y_prime)
    q05_Y_prime = min([Y_prime_star Y_prime]);
end

q95_Y_prime = max(Y_prime_sorted(cum_Z_sorted <= 0.95)); 

% lower tail SD
Std_Y_prime_low = sqrt( ...
    sum( ...
            Z_prob.*p.pi.*(log(Y_prime_star) - Exp_Y_prime).^2.*(log(Y_prime_star) <= log(Median_Y_prime)) + ...
            Z_prob.*(1-p.pi).*(log(Y_prime) - Exp_Y_prime).^2.*(log(Y_prime) <= log(Median_Y_prime)) ...
        ) ...
    );

% upper tail SD
Std_Y_prime_high = sqrt( ...
    sum( ...
            Z_prob.*p.pi.*(log(Y_prime_star) - Exp_Y_prime).^2.*(log(Y_prime_star) > log(Median_Y_prime)) + ...
            Z_prob.*(1-p.pi).*(log(Y_prime) - Exp_Y_prime).^2.*(log(Y_prime) > log(Median_Y_prime)) ...
        ) ...
    );

%--------------------------------------------------------------------------
% return on deposits
%--------------------------------------------------------------------------
Exp_U_C_H = Z_prob*( ...
    (1-p.pi)*sdf + ...
    p.pi*sdf_star)';

R_D_prime_star = 1/Exp_U_C_H;

%--------------------------------------------------------------------------
% risk-free rate
%--------------------------------------------------------------------------
Exp_U_C_H            = sum( ...
                    Z_prob.*( ...
                        (1-p.pi).*sdf ...
                        + p.pi.*sdf_star ...
                    ) ...
                );

R_RF_prime_star         = 1/Exp_U_C_H;

%--------------------------------------------------------------------------
% Household capital FOC expectation
%--------------------------------------------------------------------------
Exp_dV_H_dK = Z_prob*( ...
    (1-p.pi)*sdf.*R_K_prime + ...
    p.pi*sdf_star.*R_K_prime_star)';

%--------------------------------------------------------------------------
% FOC
%--------------------------------------------------------------------------
foc_residual = zeros(2,1);

foc_residual(1) = Q + p.eta_H*(steady.K - p.zeta_H) - Exp_dV_H_dK;

foc_residual(2) = C_H + p.eta_H/2*(steady.K - p.zeta_H)^2 - Y;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Additional Variables
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
add = struct;
add.C_H             = C_H;
add.Q               = Q;
add.R_D_prime       = R_D_prime_star;
add.R_RF_prime      = R_RF_prime_star;
add.Exp_R_K_prime   = Exp_R_K_prime;
add.Exp_V_H_prime   = Exp_V_H_prime;
add.Y               = Y;
add.phi_S           = 0;
add.D_prime         = 0;
add.psi             = 0;

expc = struct;
expc.R_K_prime      = R_K_prime;
expc.R_K_prime_star = R_K_prime_star;
expc.Exp_R_K_prime  = Exp_R_K_prime;
expc.R_D_prime      = R_D_prime_star;
expc.R_RF_prime     = R_D_prime_star;
expc.R_K_S_prime    = Exp_R_K_prime;
expc.Omega_S        = 0;
expc.Exp_R_S_prime  = 0;
expc.Exp_V_K_H      = Exp_dV_H_dK;
expc.Exp_dY         = Exp_Y_prime;
expc.Std_dY         = Std_Y_prime;
expc.Std_dY_low     = Std_Y_prime_low;
expc.Std_dY_high    = Std_Y_prime_high;
expc.VIX            = VIX;
