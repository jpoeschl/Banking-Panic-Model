function [foc_residual,add,expc] = FOC_anti(p, choices, states, ...
    nextVals,nextVals_Run,nextStates_n2n,nextStates_n2r,Z_prob,nextDefs,steady,steady_stoch)
% FOC_anti computes the no run FOC in the case with anticipated runs

%--------------------------------------------------------------------------
% Get all variables passed to the function
%--------------------------------------------------------------------------

getVariables

%--------------------------------------------------------------------------
% Static equations
%--------------------------------------------------------------------------

add = computeAdditionalVariables(p, choices, states, ...
    nextVals,nextVals_Run,nextStates_n2n,nextStates_n2r,Z_prob,nextDefs,steady,steady_stoch);

%--------------------------------------------------------------------------
% Expectations
%--------------------------------------------------------------------------

expc = computeExpectations_FOC(p, choices, states, ...
    nextVals,nextVals_Run,nextStates_n2n,nextStates_n2r,Z_prob,nextDefs,steady,steady_stoch);

%--------------------------------------------------------------------------
% First-order conditions
%--------------------------------------------------------------------------
foc_residual = zeros(3,1);

foc_residual(1) = Q + add.f_H - expc.Exp_V_K_H;

foc_residual(2) = C_H - (add.Y - p.eta_H/2*(S_H_prime - p.zeta_H)^2 - p.sigma_S*N_S);

foc_residual(3) = p.psi*add.phi_S - expc.Omega_S;
