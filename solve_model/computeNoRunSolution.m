function [pols,vals] = computeNoRunSolution(p,steady,grd,states_no_run,funs,funs_run, ...
    pols_old,steady_stoch,options)

Z_prob_ext      = kron(grd.Xi_prob,grd.Z_prob);

vec_N_S     = states_no_run(:,1);
vec_log_Z       = states_no_run(:,2); 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% preallocate
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec_Y           = zeros(grd.n_total,1);
vec_S_H_prime   = zeros(grd.n_total,1);
vec_S_S_prime   = zeros(grd.n_total,1);
vec_phi_S       = zeros(grd.n_total,1);
vec_phi_S_tilde = zeros(grd.n_total,1);
vec_C_H         = zeros(grd.n_total,1);
vec_D_prime     = zeros(grd.n_total,1);
vec_Q           = zeros(grd.n_total,1);
vec_R_D_prime   = zeros(grd.n_total,1);
vec_R_RF_prime  = zeros(grd.n_total,1);
vec_Exp_R_K_prime = zeros(grd.n_total,1);
vec_Exp_R_S_prime = zeros(grd.n_total,1);
vec_Exp_V_H     = zeros(grd.n_total,1);
vec_psi         = zeros(grd.n_total,1); 
vec_phi_bar     = zeros(grd.n_total,1); 
vec_Exp_dY      = zeros(grd.n_total,1); 
vec_Std_dY      = zeros(grd.n_total,1);
vec_Std_dY_low  = zeros(grd.n_total,1); 
vec_Std_dY_high = zeros(grd.n_total,1); 
vec_VIX         = zeros(grd.n_total,1);
vec_E_SDF_1     = zeros(grd.n_total,1);
vec_E_SDF_2     = zeros(grd.n_total,1);
vec_f_H         = zeros(grd.n_total,1);
vec_E_Omega_tilde = zeros(grd.n_total,1);
vec_Omega_S     = zeros(grd.n_total,1);

vec_N_S_prime_n2n   = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
vec_N_S_prime_n2r   = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
vec_p_prime         = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
vec_x_D_prime       = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
vec_x_D_prime_star  = zeros(grd.n_total,grd.n_Z*grd.n_Xi);

vec_Y_prime         = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
vec_Y_prime_star    = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
vec_p_prime_plus    = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
vec_p_prime_minus   = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
vec_x_D_prime_star_plus    = ones(grd.n_total,grd.n_Z*grd.n_Xi);
vec_x_D_prime_star_minus   = ones(grd.n_total,grd.n_Z*grd.n_Xi);
vec_R_K_prime       = ones(grd.n_total,grd.n_Z*grd.n_Xi);
vec_R_K_prime_star  = ones(grd.n_total,grd.n_Z*grd.n_Xi);

exitFlag = zeros(grd.n_total,1);

parfor ii = 1:grd.n_total     
        
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Law of motion for the exogenous state
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if p.linear_Z == 0
        if p.MIT_shock == 0

            log_Z_prime = (1-p.rho_Z)*log(p.mu_Z) + ...
                p.rho_Z*vec_log_Z(ii,1) + ...
                p.sigma_Z*repmat(grd.eps_Z,grd.n_Xi,1);

        elseif p.MIT_shock == 1

            log_Z_prime = (1-p.rho_Z)*log(p.mu_Z) + ...
                p.rho_Z*vec_log_Z(ii,1) + ...
                p.sigma_Z*repmat(grd.eps_Z,grd.n_Xi,1);

        end
    else
        
        log_Z_prime = (1-p.rho_Z)*p.mu_Z + ...
                p.rho_Z*vec_log_Z(ii,1) + ...
                p.sigma_Z*repmat(grd.eps_Z,grd.n_Xi,1);        
        
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Collect the next period state variables
    % Compute the next period policy and value functions
    % Compute the next period default policies and recovery rates
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%        
    % n2n
    nextStates_n2n = [ ...
        pols_old.N_S_prime_n2n(ii,:)' ...
        log_Z_prime ...
        ];

    [ nextVals_n2n ] = computeExpectations( nextStates_n2n,funs );

    % n2r
    nextStates_n2r = [ ...
        log_Z_prime ...
        ];

    [ nextVals_n2r ] = computeExpectations( nextStates_n2r,funs_run );
    
    nextDef     = cell(7,1);
    nextDef{1}  = bound(pols_old.x_D_prime(ii,:),0,1);
    nextDef{2}  = bound(pols_old.x_D_prime_star(ii,:),0,1);
    nextDef{3}  = pols_old.p_prime(ii,:);
    nextDef{4}  = pols_old.p_prime_plus(ii,:);
    nextDef{5}  = pols_old.p_prime_minus(ii,:);
    nextDef{6}  = pols_old.x_D_prime_star_plus(ii,:);
    nextDef{7}  = pols_old.x_D_prime_star_minus(ii,:);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Solve the System of FOC without binding CR
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   
    handle = @(x) FOC_anti(p,x, ...
        states_no_run(ii,:),nextVals_n2n,nextVals_n2r, ...
        nextStates_n2n,nextStates_n2r,Z_prob_ext',nextDef,steady,steady_stoch);
    
    x0 = [pols_old.K_H_prime(ii,1);
            pols_old.C_H(ii,1);
            pols_old.Q(ii,1)];  
    
    [x1,fVal,exitFlag(ii)] = fsolve(handle,x0,options);
    
        if exitFlag(ii) < 1            
            % if the solver doesn't find a solution, try a different guess

             x01 = [pols_old.K_H_prime(ii,1);
                steady.C_H;
                pols_old.Q(ii,1)]; 

            [x1,fVal,exitFlag(ii)] = fsolve(handle,x01,options);

        end
        
        if exitFlag(ii) < 1
            % if the solver doesn't find a solution, try another different guess
            
            x02 = x0 - 1e-2;

            [x1,fVal,exitFlag(ii)] = fsolve(handle,x02,options);

        end
        
    [~,add,expc] = handle(x1);
    
    vec_phi_S_tilde(ii,1) = add.phi_S;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Store Solution
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    vec_S_H_prime(ii,1) = x1(1);
    vec_S_S_prime(ii,1) = steady.K - x1(1);           
    vec_C_H(ii,1)       = x1(2);
    
    vec_Y(ii,1)         = add.Y;
    vec_phi_S(ii,1)     = add.phi_S; 
    vec_D_prime(ii,1)   = add.D_prime;
    vec_Q(ii,1)         = x1(3);
    vec_psi(ii,1)       = add.psi;
    vec_f_H(ii,1)       = add.f_H;
    
    vec_Omega_S(ii,1)       = expc.Omega_S;
    vec_R_D_prime(ii,1)     = expc.R_D_prime;
    vec_R_RF_prime(ii,1)    = expc.R_RF_prime;
    vec_Exp_R_K_prime(ii,1) = expc.Exp_R_K_prime;
    vec_Exp_V_H(ii,1)       = expc.Exp_V_H_prime;
    vec_Exp_dY(ii,1)        = expc.Exp_dY;
    vec_Std_dY(ii,1)        = expc.Std_dY;
    vec_Std_dY_low(ii,1)    = expc.Std_dY_low;
    vec_Std_dY_high(ii,1)   = expc.Std_dY_high;
    vec_Y_prime(ii,:)       = expc.Y_prime;
    vec_Y_prime_star(ii,:)  = expc.Y_prime_star;
    vec_VIX(ii,:)           = expc.VIX;
    vec_E_SDF_1(ii,:)       = expc.E_SDF_1;
    vec_E_SDF_2(ii,:)       = expc.E_SDF_2;
    vec_R_K_prime(ii,:)     = expc.R_K_prime/add.Q;
    vec_R_K_prime_star(ii,:)= expc.R_K_prime_star/add.Q;
    vec_E_Omega_tilde(ii,:) = expc.E_Omega_tilde;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Update the Net Worth
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [vec_N_S_prime_n2n(ii,:),vec_N_S_prime_n2r(ii,:),def] = ...
        N_prime_both(p,x1, ...
        states_no_run(ii,:),nextVals_n2n,nextVals_n2r, ...
        nextStates_n2n,nextStates_n2r,Z_prob_ext',nextDef,steady,steady_stoch,add,expc);
    
    vec_x_D_prime(ii,:)             = def.x_D_prime;
    vec_x_D_prime_star(ii,:)        = def.x_D_prime_star;
    vec_p_prime(ii,:)               = def.p_prime;
    vec_p_prime_plus(ii,:)          = def.p_prime_plus;
    vec_p_prime_minus(ii,:)         = def.p_prime_minus;
    vec_x_D_prime_star_plus(ii,:)   = def.x_D_prime_star_plus;
    vec_x_D_prime_star_minus(ii,:)  = def.x_D_prime_star_minus;
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Check that a solution has been found
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if min(exitFlag) < 1
    error('No Solution Found')
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Make sure that net worth is on the grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec_N_S_prime_n2n = min(vec_N_S_prime_n2n,funs.orig_max(1));
vec_N_S_prime_n2r = min(vec_N_S_prime_n2r,funs.orig_max(1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Store Solution
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

pols = struct;

pols.K_H_prime   = vec_S_H_prime;
pols.K_S_prime   = vec_S_S_prime;
pols.phi_S       = vec_phi_S;
pols.C_H         = vec_C_H;
pols.Q           = vec_Q;
pols.R_D_prime   = vec_R_D_prime;
pols.R_RF_prime  = vec_R_RF_prime;
pols.Exp_R_K_prime = vec_Exp_R_K_prime;
pols.Exp_R_S_prime = vec_Exp_R_S_prime;
pols.psi         = vec_psi;
pols.phi_bar     = vec_phi_bar;
pols.phi_S_tilde = vec_phi_S_tilde;
pols.f_H         = vec_f_H;
pols.E_Omega_tilde = vec_E_Omega_tilde;

pols.N_S_prime_n2n   = vec_N_S_prime_n2n;
pols.N_S_prime_n2r   = vec_N_S_prime_n2r;
pols.x_D_prime       = vec_x_D_prime;
pols.x_D_prime_star  = vec_x_D_prime_star;
pols.p_prime         = vec_p_prime;
pols.Exp_dY          = vec_Exp_dY;
pols.Std_dY          = vec_Std_dY;
pols.Std_dY_low      = vec_Std_dY_low;
pols.Std_dY_high     = vec_Std_dY_high;
pols.Y_prime         = vec_Y_prime;
pols.Y_prime_star    = vec_Y_prime_star;
pols.VIX             = vec_VIX;
pols.E_SDF_1         = vec_E_SDF_1;
pols.E_SDF_2         = vec_E_SDF_2;
pols.R_K_prime       = vec_R_K_prime;
pols.R_K_prime_star  = vec_R_K_prime_star;
pols.D_prime = vec_D_prime;

pols.p_prime_plus   = vec_p_prime_plus;
pols.p_prime_minus  = vec_p_prime_minus;
pols.x_D_prime_star_plus    = vec_x_D_prime_star_plus;
pols.x_D_prime_star_minus   = vec_x_D_prime_star_minus;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Update the Value Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
n_S = (vec_N_S - p.exoInc)/(1-p.sigma_S);

vals = struct;
vals.C_H = pols.C_H;

if p.sigma ~= 1
    vals.V_H = ((1-p.beta)*pols.C_H.^(1-p.sigma) + p.beta*vec_Exp_V_H.^(1-p.sigma)).^(1/(1-p.sigma));
else
    vals.V_H = (1-p.beta)*log(pols.C_H) + p.beta*vec_Exp_V_H;
end

vals.V_S = (p.sigma_S + (1-p.sigma_S)*vec_Omega_S).*n_S;
vals.Q   = pols.Q;
vals.Y   = vec_Y;