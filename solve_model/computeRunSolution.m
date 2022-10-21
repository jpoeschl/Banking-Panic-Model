function [pols_run,vals_run] = computeRunSolution(p,steady,grd,states_run,funs,funs_run, ...
    pols_run_old,steady_stoch,options)

Z_prob_ext      = kron(grd.Xi_prob,grd.Z_prob);

vec_log_Z   = states_run(:,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Preallocate
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec_S_H_prime_star  = zeros(grd.n_total_run,1);
vec_C_H_star        = zeros(grd.n_total_run,1);
vec_Q_star          = zeros(grd.n_total_run,1);
vec_R_D_prime_star  = zeros(grd.n_total_run,1);
vec_R_RF_prime_star = zeros(grd.n_total_run,1);
vec_Exp_R_K_prime   = zeros(grd.n_total_run,1);
vec_Exp_V_H         = zeros(grd.n_total_run,1);
vec_Exp_dY         = zeros(grd.n_total_run,1);
vec_Std_dY         = zeros(grd.n_total_run,1);
vec_Std_dY_low     = zeros(grd.n_total_run,1);
vec_Std_dY_high    = zeros(grd.n_total_run,1);
vec_q05_dY         = zeros(grd.n_total_run,1);
vec_q95_dY         = zeros(grd.n_total_run,1);
vec_Y              = zeros(grd.n_total_run,1);
vec_VIX            = zeros(grd.n_total_run,1);

vec_N_S_prime_r2n  = zeros(grd.n_total_run,grd.n_Z*grd.n_Xi);

exitFlag            = zeros(grd.n_total_run,1);

parfor ii = 1:grd.n_total_run      
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Aggregate LoM for Z'
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if p.linear_Z == 0
        log_Z_prime = (1-p.rho_Z)*log(p.mu_Z) + ...
            p.rho_Z*vec_log_Z(ii,1) + ...
            p.sigma_Z*repmat(grd.eps_Z,grd.n_Xi,1);   
    else
        log_Z_prime = (1-p.rho_Z)*p.mu_Z + ...
            p.rho_Z*vec_log_Z(ii,1) + ...
            p.sigma_Z*repmat(grd.eps_Z,grd.n_Xi,1); 
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Next Period Value Functions
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%      
    nextStates_r2n = [ ...
        pols_run_old.N_S_prime(ii,:)' ...
        log_Z_prime ...
        ];            

    nextStates_r2r    = [ ...
        log_Z_prime];

    nextVals_r2n = computeExpectations(nextStates_r2n,funs);

    nextVals_r2r = computeExpectations(nextStates_r2r,funs_run);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Solve the System of FOC
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    handle = @(x) FOC_run(p,x, ...
        states_run(ii,:),nextVals_r2n,nextVals_r2r,nextStates_r2n, ...
        nextStates_r2r,Z_prob_ext',steady, steady_stoch);        

    x0 = [pols_run_old.C_H(ii,1)
        pols_run_old.Q(ii,1)];

    [x1,~,exitFlag(ii)] = fsolve(handle,x0,options);      

    [~,add,expc] = handle(x1);
    
    if exitFlag(ii) ~= 1
        % deal with the issue with negative investment     
        x0 = [(1-p.delta)*vec_K(ii) + vec_I_old(ii);
            pols_run_old.Q(ii,1)];

        [x1,~,exitFlag(ii)] = fsolve(handle,x0,options);      

        [~,add,expc] = handle(x1);
        
    end
    
    if exitFlag(ii) < 1
        
        disp(exitFlag(ii))
        
        error('No solution found')
        
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Store Solution
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    vec_C_H_star(ii,1)          = add.C_H;
    vec_Q_star(ii,1)            = add.Q;
    vec_R_D_prime_star(ii,1)    = add.R_D_prime;
    vec_R_RF_prime_star(ii,1)   = add.R_RF_prime;
    vec_Exp_R_K_prime(ii,1)     = add.Exp_R_K_prime;
    vec_Exp_V_H(ii,1)           = add.Exp_V_H_prime;
    vec_Exp_dY(ii,1)            = expc.Exp_dY;
    vec_Std_dY(ii,1)            = expc.Std_dY;
    vec_Std_dY_low(ii,1)        = expc.Std_dY_low;
    vec_Std_dY_high(ii,1)       = expc.Std_dY_high;
    vec_Y(ii,1)                 = add.Y;
    vec_VIX(ii,1)               = expc.VIX;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Update the Net Worth
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    vec_N_S_prime_r2n(ii,:) = (2-p.sigma_S)*p.exoInc*ones(1,grd.n_Z*grd.n_Xi);
end

vec_N_S_prime_r2n = min(vec_N_S_prime_r2n,funs_run.orig_max(1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Store Solution
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

pols_run = struct;
pols_run.N_S_prime      = vec_N_S_prime_r2n;
pols_run.C_H            = vec_C_H_star;
pols_run.Q              = vec_Q_star;
pols_run.Exp_R_K_prime  = vec_Exp_R_K_prime;
pols_run.R_RF_prime     = vec_R_RF_prime_star;
pols_run.R_D_prime      = vec_R_D_prime_star;
pols_run.Exp_dY         = vec_Exp_dY;
pols_run.Std_dY         = vec_Std_dY;
pols_run.Std_dY_low     = vec_Std_dY_low;
pols_run.Std_dY_high    = vec_Std_dY_high;
pols_run.q05_dY         = vec_q05_dY;
pols_run.q95_dY         = vec_q95_dY;
pols_run.VIX            = vec_VIX;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Update the Value Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
vals_run = struct;

vals_run.C_H    = pols_run.C_H;

if p.sigma ~= 1
    vals_run.V_H    = ((1-p.beta)*pols_run.C_H.^(1-p.sigma) + p.beta*vec_Exp_V_H.^(1-p.sigma)).^(1/(1-p.sigma));
else
    vals_run.V_H    = ((1-p.beta)*log(pols_run.C_H) + p.beta*vec_Exp_V_H);
end
vals_run.Q      = pols_run.Q;
vals_run.Y      = vec_Y;