function steady_state_deviation = calibrate_SS(params,p)

p.mu_Z = params(1);
p.W = params(2);
p.zeta_H = params(3);
p.sigma_S = params(4);
p.psi = params(5);
p.exoInc = params(6);

K = 1;

handle = @(x) computeSteadyState(x,p);

x0 = [1 0.6 0.1]'*K;
x1 = fsolve(handle,x0);

[~,steady] = handle(x1);

model_moments = [steady.Q steady.R_K steady.K_H steady.N_S steady.C_H steady.phi_S];

data_moments = [1 1.0504^0.25 
