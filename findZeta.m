p_eta = 0.028;

p = setParams('EZ','with_runs','no_cr');

K = ((1.05^0.25 - (1 - p.delta))/p.alpha/exp(p.mu_Z_n))^(1/(p.alpha-1));

handle = @(x) computeSteadyState(x,p);

x0 = [0.4 0.6 0.1]'*K;
x1 = fsolve(handle,x0);

[~,steady] = handle(x1);

p_zeta = steady.K_H/steady.K - 1/p_eta*(steady.R_K/steady.R_D - 1)