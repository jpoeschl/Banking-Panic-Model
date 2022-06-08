function [N_S_prime,N_S_prime_star,def] = N_prime_both(p, choices, states, ...
    nextVals,nextVals_Run,nextStates_n2n,nextStates_n2r,Z_prob,nextDefs,steady,steady_stoch,add,expc)
% HH_RB_SB_compute_N_prime computes the next period net worth

%--------------------------------------------------------------------------
% Get all variables passed to the function
%--------------------------------------------------------------------------

getVariables

%--------------------------------------------------------------------------
% Recovery rate on deposits
%--------------------------------------------------------------------------
x_D_prime = (expc.R_K_prime/add.Q./expc.R_D_prime).*(add.phi_S./(add.phi_S - 1));
x_D_prime_star = (expc.R_K_prime_star/add.Q./expc.R_D_prime).*(add.phi_S./(add.phi_S - 1));

%--------------------------------------------------------------------------
% derivative of the recvoery rate with respect to leverage
%--------------------------------------------------------------------------
epsVal = p.eps;
x_D_prime_plus = (expc.R_K_prime/add.Q./expc.R_D_prime).* ...
    ((add.phi_S + epsVal)./(add.phi_S + epsVal - 1));
x_D_prime_star_plus = (expc.R_K_prime_star/add.Q./expc.R_D_prime).* ...
    ((add.phi_S + epsVal)./(add.phi_S + epsVal - 1));

x_D_prime_minus = (expc.R_K_prime/add.Q./expc.R_D_prime).* ...
    ((add.phi_S + epsVal)./(add.phi_S + epsVal - 1));
x_D_prime_star_minus = (expc.R_K_prime_star/add.Q./expc.R_D_prime).* ...
    ((add.phi_S + epsVal)./(add.phi_S + epsVal - 1));

%--------------------------------------------------------------------------
% Sunspot probability
%--------------------------------------------------------------------------
sunspot_prob = p.pi_start;

%--------------------------------------------------------------------------
% Add a small shock to the recovery rate to ensure that it is smooth
% Probability that x_D_prime < 1
%--------------------------------------------------------------------------

tolVal = 1e-3;

cdf_I = normcdf(1-x_D_prime,0,tolVal);
cdf_R = normcdf(1-x_D_prime_star,0,tolVal);

cdf_I_plus = normcdf(1-x_D_prime_plus,0,tolVal);
cdf_R_plus = normcdf(1-x_D_prime_star_plus,0,tolVal);

cdf_I_minus = normcdf(1-x_D_prime_minus,0,tolVal);
cdf_R_minus = normcdf(1-x_D_prime_star_minus,0,tolVal);

%--------------------------------------------------------------------------
% Bank Default Probability
%--------------------------------------------------------------------------
p_prime = cdf_I.*sunspot_prob + ...
    (cdf_R - cdf_I).*sunspot_prob + ...
    (1-cdf_R)*0;

p_prime_plus = cdf_I_plus.*sunspot_prob + ...
    (cdf_R_plus - cdf_I_plus).*sunspot_prob + ...
    (1-cdf_R_plus)*0;

p_prime_minus = cdf_I_minus.*sunspot_prob + ...
    (cdf_R_minus - cdf_I_minus).*sunspot_prob + ...
    (1-cdf_R_minus)*0;

%--------------------------------------------------------------------------
% Law of motion for net worth
%--------------------------------------------------------------------------
N_S_prime = (expc.R_K_prime.*S_S_prime ...
    - expc.R_D_prime.*add.D_prime)*(1-p.sigma_S) + p.exoInc;  % /////

N_S_prime_star = zeros(size(N_S_prime));  % /////

%--------------------------------------------------------------------------
% store
%--------------------------------------------------------------------------
def = struct;
def.x_D_prime               = x_D_prime;
def.x_D_prime_star          = x_D_prime_star;
def.p_prime                 = p_prime;
def.p_prime_plus            = p_prime_plus;
def.p_prime_minus           = p_prime_minus;
def.x_D_prime_star_plus     = x_D_prime_star_plus;
def.x_D_prime_star_minus    = x_D_prime_star_minus;