function [foc_residual,add,expc] = FOC_anti_with_CR(p, x0, states, ...
    nextVals,nextVals_Run,nextStates_n2n,nextStates_n2r,Z_prob,nextDefs,handle_mu,steady,steady_stoch)
% FOC_anti computes the no run FOC in the case with anticipated runs

% Choices
S_H_prime   = x0(1);
S_S_prime   = x0(2);
C_H         = x0(3);

% LoMs
S_prime     = S_H_prime + S_S_prime;

% Future Policy Functions, No Run
C_H_prime = nextVals{1};
V_H_prime = nextVals{5};

% Future Policy Functions, Run
C_H_prime_star = nextVals_Run{1};
V_H_prime_star = nextVals_Run{4};

% Future run recoveries and probabilities
p_prime         = nextDefs{7};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stochastic discount factor
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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
        V_H_prime.^(p.sigma - p.gamma)./ ...
        Exp_V_H_prime.^(p.sigma - p.gamma);

sdf = util(C_H_prime,V_H_prime);
sdf_star = util(C_H_prime_star,V_H_prime_star);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Decomposition of the SDF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

E_SDF_1 = sum(Z_prob.*( ...
                (1-p_prime).*(C_H_prime/C_H).^(-p.sigma) + ...
                p_prime.*(C_H_prime_star/C_H).^(-p.sigma)));
                
E_SDF_2 = sum(Z_prob.*( ...
                (1-p_prime).*(V_H_prime./Exp_V_H_prime).^(p.sigma - p.gamma) + ...
                p_prime.*(V_H_prime_star./Exp_V_H_prime).^(p.sigma - p.gamma))); ...

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Additional Variables
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

add = computeAdditionalVariables(p, x0, states, ...
    nextVals,nextVals_Run,nextStates_n2n,nextStates_n2r,Z_prob,nextDefs,sdf,sdf_star,steady_stoch);

add.f_H = p.eta_H*max(S_H_prime/S_prime - p.zeta,0);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Expectations
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

expc = computeExpectations_FOC(p, x0, states, ...
    nextVals,nextVals_Run,nextStates_n2n,nextStates_n2r,Z_prob,nextDefs,sdf,sdf_star,add,steady,steady_stoch);

expc.Exp_V_H_prime = Exp_V_H_prime;
expc.E_SDF_1       = E_SDF_1;
expc.E_SDF_2       = E_SDF_2;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FOC
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
foc_residual = zeros(3,1);

foc_residual(1) = add.Q + add.f_H - expc.Exp_V_K_H;

foc_residual(2) = C_H - (add.Y - add.I - add.adj_cost);

foc_residual(3) = add.phi_S - expc.phi_bar;