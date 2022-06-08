function expc = computeExpectations_FOC(p, choices, states, ...
    nextVals,nextVals_Run,nextStates_n2n,nextStates_n2r,Z_prob,nextDefs,steady,steady_stoch)

%--------------------------------------------------------------------------
% Get all variables passed to the function
%--------------------------------------------------------------------------

getVariables

%--------------------------------------------------------------------------
% next period return on capital
%--------------------------------------------------------------------------

R_K_prime       = Z_prime + Q_prime;
R_K_prime_star  = Z_prime + Q_prime_star;

%--------------------------------------------------------------------------
% next period incumbent bank net worth
%--------------------------------------------------------------------------

%--------------------------------------------------------------------------
% Household stochastic discount factor
%--------------------------------------------------------------------------

if p.gamma ~= 1
    Exp_V_H_prime = sum(Z_prob.*( ...
                            (1-p_prime).*V_H_prime.^(1-p.gamma) + ...
                            p_prime.*V_H_prime_star.^(1-p.gamma))).^(1/(1-p.gamma));
else
    Exp_V_H_prime = sum(Z_prob.*( ...
                            (1-p_prime).*V_H_prime + ...
                            p_prime.*V_H_prime_star));
end

util = @(C_H_prime,V_H_prime) ...
    p.beta*(C_H_prime/C_H).^(-p.sigma).* ...
        (V_H_prime./Exp_V_H_prime).^(p.sigma - p.gamma);

sdf = util(C_H_prime,V_H_prime);
sdf_star = util(C_H_prime_star,V_H_prime_star);

%--------------------------------------------------------------------------
% Decomposition of the SDF
%--------------------------------------------------------------------------

E_SDF_1 = sum(Z_prob.*( ...
                (1-p_prime).*(C_H_prime/C_H).^(-p.sigma) + ...
                p_prime.*(C_H_prime_star/C_H).^(-p.sigma)));
                
E_SDF_2 = sum(Z_prob.*( ...
                (1-p_prime).*(V_H_prime./Exp_V_H_prime).^(p.sigma - p.gamma) + ...
                p_prime.*(V_H_prime_star./Exp_V_H_prime).^(p.sigma - p.gamma))); ...

%--------------------------------------------------------------------------
% Expected return on capital
%--------------------------------------------------------------------------
Exp_R_K_prime = sum(Z_prob.* ...
    ((1-p_prime).*R_K_prime + p_prime.*R_K_prime_star)) ...
    /Q;

%--------------------------------------------------------------------------
% next period output distribution
%--------------------------------------------------------------------------

% Mean
Exp_Y_prime = sum(Z_prob.*(p_prime.*log(Y_prime_star) + (1-p_prime).*log(Y_prime)));

% Standard Deviation
Std_Y_prime = sqrt( ...
                sum( ...
                        Z_prob.*p_prime.*(log(Y_prime_star) - Exp_Y_prime).^2 + ...
                        Z_prob.*(1-p_prime).*(log(Y_prime) - Exp_Y_prime).^2 ...
                    ) ...
                );
            
% Median
Y_prime_vals = [Y_prime_star Y_prime];
Z_vals  = [p_prime.*Z_prob (1-p_prime).*Z_prob];

[Y_prime_sorted,Y_prime_index] = sort(Y_prime_vals,'ascend');
Z_sorted = Z_vals(Y_prime_index);
cum_Z_sorted = cumsum(Z_sorted);

Median_Y_prime = max(Y_prime_sorted(cum_Z_sorted <= 0.5));

% Lower Tail SD
Std_Y_prime_low = sqrt( ...
    sum( ...
            Z_prob.*p_prime.*(log(Y_prime_star) - Exp_Y_prime).^2.*(log(Y_prime_star) <= log(Median_Y_prime)) + ...
            Z_prob.*(1-p_prime).*(log(Y_prime) - Exp_Y_prime).^2.*(log(Y_prime) <= log(Median_Y_prime)) ...
        ) ...
    );

% Upper Tail SD
Std_Y_prime_high = sqrt( ...
    sum( ...
            Z_prob.*p_prime.*(log(Y_prime_star) - Exp_Y_prime).^2.*(log(Y_prime_star) > log(Median_Y_prime)) + ...
            Z_prob.*(1-p_prime).*(log(Y_prime) - Exp_Y_prime).^2.*(log(Y_prime) > log(Median_Y_prime)) ...
        ) ...
    );

%--------------------------------------------------------------------------
% deposit rate
%--------------------------------------------------------------------------
            
R_D_prime       = 1/sum(Z_prob.* ...
                            ( ...
                                p_prime.*sdf_star.*x_D_prime_star + ...
                                (1-p_prime).*sdf ...
                            ) ...
                        );
                    
R_D_prime_plus       = 1/sum(Z_prob.* ...
                            ( ...
                                p_prime_plus.*sdf_star.*x_D_prime_star_plus + ...
                                (1-p_prime_plus).*sdf ...
                            ) ...
                        );
                    
R_D_prime_minus       = 1/sum(Z_prob.* ...
                            ( ...
                                p_prime_minus.*sdf_star.*x_D_prime_star_minus + ...
                                (1-p_prime_minus).*sdf ...
                            ) ...
                        );
                    
dR_D_prime = (R_D_prime_plus - R_D_prime_minus)/2/p.eps;

%--------------------------------------------------------------------------
% risk-free rate
%--------------------------------------------------------------------------
Exp_U_C_H            = sum(Z_prob.* ...
                    ( ...
                        (1-p_prime).*sdf ...
                        + p_prime.*sdf_star ...
                    ) ...
                );

R_RF_prime         = 1/Exp_U_C_H;

%--------------------------------------------------------------------------
% VIX
%--------------------------------------------------------------------------

% % return of debt, non-financial firms
% R_D_NF_prime = (1+p.eta_H*max(S_H_prime/K - p.zeta,0))*R_D_prime;
% 
% % return on equity, non-financial firms
% R_E_NF_prime = 1/(1-p.lambda)*(R_K_prime/Q - p.lambda*R_D_NF_prime);
% R_E_NF_prime_star = 1/(1-p.lambda)*(R_K_prime_star/Q - p.lambda*R_D_NF_prime);
% 
% Exp_R_E_NF_prime = sum(Z_prob.* ...
%     ((1-p_prime).*R_E_NF_prime + p_prime.*R_E_NF_prime_star));

VIX = 100*sqrt( ...
                4*sum( ...
                        Z_prob.*p_prime.*(R_K_prime_star/Q - Exp_R_K_prime).^2 + ...
                        Z_prob.*(1-p_prime).*(R_K_prime/Q - Exp_R_K_prime).^2 ...
                    ) ...
                );
            
% VIX = 100*sqrt( ...
%     4*sum( ...
%             Z_prob.*p_prime.*(R_E_NF_prime_star - Exp_R_E_NF_prime).^2 + ...
%             Z_prob.*(1-p_prime).*(R_E_NF_prime - Exp_R_E_NF_prime).^2 ...
%         ) ...
%     );

%--------------------------------------------------------------------------
% Expected return on capital, banks
%--------------------------------------------------------------------------
Omega_S_prime = V_S_prime./n_S_prime;

% with negative net worth, value of net worth is zero
Omega_S_prime(n_S_prime <= 0) = 0;

% with positive net worth, value of net worth cannot be less than one
Omega_S_prime(Omega_S_prime < 1 & n_S_prime > 0) = 1;

% upper bound for Omega
Omega_S_prime(Omega_S_prime > p.Omega_S_bar) = p.Omega_S_bar;

% in a run, the value of net worth is 0
Omega_S_prime_star = 0;

Exp_R_K_S_prime = sum(Z_prob.* ...
    ((1-p_prime).*Omega_S_prime.*R_K_prime + ... 
    + p_prime.*Omega_S_prime_star.*R_K_prime_star)) ...
    /Q;

%--------------------------------------------------------------------------
% Expected return on bank equity
%--------------------------------------------------------------------------
EV_S = sum(Z_prob.*(1-p_prime).*sdf.*Omega_S_prime.*n_S_prime);

Omega_S = EV_S/N_S;

E_Omega_tilde = sum(Z_prob.*(1-p_prime).*sdf.*Omega_S_prime);

%--------------------------------------------------------------------------
% Household expectations
%--------------------------------------------------------------------------
Exp_V_K_H = sum(Z_prob.*( ...
        (1-p_prime).*sdf.*R_K_prime + ...
        p_prime.*sdf_star.*R_K_prime_star) ...
    );

%--------------------------------------------------------------------------
% Capital Requirement
%--------------------------------------------------------------------------

% tau = p.tau*(add.I/add.Y - p.delta);
% 
% if p.ccyb_alt == 0
%     phi_bar         = max(p.phi_bar*steady_stoch.phi_S*exp(p.tau*(log(N_S) - log(steady_stoch.N_S))),p.phi_min);
% %     phi_bar     = max(p.phi_bar*steady.phi_S*exp(p.tau*(log(N_S) - steady.N_S)),p.phi_min);
% elseif p.ccyb_alt == 1
%     phi_bar = p.phi_bar*steady_stoch.phi_S*exp(p.tau*(log(Omega_S) - log(steady_stoch.Omega_S)));
% end

%--------------------------------------------------------------------------
% Store
%--------------------------------------------------------------------------

expc = struct;
expc.Exp_V_H_prime  = Exp_V_H_prime;
expc.E_SDF_1        = E_SDF_1;
expc.E_SDF_2        = E_SDF_2;
expc.R_K_prime      = R_K_prime;
expc.R_K_prime_star = R_K_prime_star;
expc.Q_prime        = Q_prime;
expc.Q_prime_star   = Q_prime_star;
expc.Exp_R_K_prime  = Exp_R_K_prime;
expc.R_D_prime      = R_D_prime;
expc.R_RF_prime     = R_RF_prime;
expc.R_K_S_prime    = Exp_R_K_S_prime;
expc.Omega_S        = Omega_S;
expc.Exp_V_K_H      = Exp_V_K_H;
expc.Y_prime        = log(Y_prime);
expc.Y_prime_star   = log(Y_prime_star);
expc.Exp_dY         = Exp_Y_prime;
expc.Std_dY         = Std_Y_prime;
expc.Std_dY_low     = Std_Y_prime_low;
expc.Std_dY_high    = Std_Y_prime_high;
expc.VIX            = VIX;
expc.E_Omega_tilde  = E_Omega_tilde;
