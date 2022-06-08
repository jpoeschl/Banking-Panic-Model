function steady_stoch_new = computeStochasticSteadyState( p,steady_stoch_old,funs,pols,grd )
%computeStochasticSteadyState computes the stochastic steady state

iter = 1;
sss_error = 10;

maxIter = 250;
tol = 1e-6;

damp = 0.5;

N_S_old     = steady_stoch_old.N_S;
K_old       = steady_stoch_old.K;
I_old       = steady_stoch_old.I;
log_Z_old   = steady_stoch_old.log_Z;

% compute the coefficients
N_S_coeffs  = funs.base_poly\pols.N_S_prime_n2n(:,grd.zeroPos);
K_coeffs    = funs.base_poly\pols.K_prime_n2n(:,grd.zeroPos);
I_coeffs    = funs.base_poly\pols.I(:,1);

while sss_error > tol && iter <= maxIter
    
    % start with the initial guess
    states = [N_S_old K_old I_old log_Z_old];
    
    % compute the state polynomial
    states_unit =  Rescale(states,funs.unit_min,funs.unit_max, ...
        funs.orig_min,funs.orig_max);
    states_poly = Smolyak_Polynomial(states_unit,funs.nDims, ...
        funs.max_approx_level,funs.elem);
    
    % compute the new state
    N_S_new     = states_poly*N_S_coeffs;
    K_new       = states_poly*K_coeffs;
    I_new       = states_poly*I_coeffs;
    Z_new       = log_Z_old;
    
    % compute the error
    sss_error = abs(N_S_new - N_S_old);
    
    % update values and go to the next iteration
    N_S_old = N_S_new*damp + N_S_old*(1-damp);
    K_old   = K_new*damp + K_old*(1-damp);
    I_old   = I_new*damp + I_old*(1-damp);
    log_Z_old   = Z_new;
    
    iter = iter + 1;
    
end

steady_stoch_new.N_S    = N_S_old;
steady_stoch_new.K      = K_old;
steady_stoch_new.I      = I_old;
steady_stoch_new.log_Z  = log_Z_old;

% compute leverage in steady state
phi_coeffs = funs.base_poly\pols.phi_S;
steady_stoch_new.phi_S = states_poly*phi_coeffs;
steady_stoch_new.Omega_S = p.psi*steady_stoch_new.phi_S;

end

