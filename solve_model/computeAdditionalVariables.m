function [add] = computeAdditionalVariables(p, choices, states, ...
    nextVals,nextVals_Run,nextStates_n2n,nextStates_n2r,Z_prob,nextDefs,steady,steady_stoch)

%--------------------------------------------------------------------------
% Get all variables passed to the function
%--------------------------------------------------------------------------

getVariables

%--------------------------------------------------------------------------
% Output and dividends
%--------------------------------------------------------------------------

Y           = Z*steady.K + (1 + Z - p.mu_Z)*p.W + p.exoInc;
r_K_prime   = Z_prime;

%--------------------------------------------------------------------------
% Banks
%--------------------------------------------------------------------------

phi_S       = Q*S_S_prime/N_S;
D_prime     = (phi_S - 1)*N_S;

%--------------------------------------------------------------------------
% Store
%--------------------------------------------------------------------------

add = struct;
add.f_H         = p.eta_H*(S_H_prime - p.zeta_H);
add.Q           = Q;
add.phi_S       = phi_S;
add.D_prime     = D_prime;
add.Y           = Y;
add.r_K_prime   = r_K_prime;
add.psi         = p.psi;
