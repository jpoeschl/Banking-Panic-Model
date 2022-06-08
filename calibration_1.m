function output = calibration_1( input )

p = setParams('EZ','with_runs','no_cr');

p.mu_A      = input(1);
p.psi       = input(2);
p.sigma_S   = input(3);
p.zeta     = input(4);

K = ((1.05^0.25 - (1 - p.delta))/p.alpha/exp(p.mu_Z_n))^(1/(p.alpha-1));

handle = @(x) computeSteadyState(x,p);

options = optimset('Display','off');

x0 = [0.4 0.6 0.1]'*K;
x1 = fsolve(handle,x0,options);

[~,steady] = handle(x1);

moments = [100*(steady.R_K^4 - steady.R_D^4); steady.K_S/steady.K; steady.K; steady.phi_S];
targets = [1.644; 0.33; 10; 10];

X = (moments - targets)./targets;

output = X'*X;

