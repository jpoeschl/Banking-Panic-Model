function [pols,pols_run,vals,vals_run] = setInitialGuess(p,steady,grd,states_no_run,states_run,filename_guess)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Check if a previous guess exists
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if exist(filename_guess,'file') == 2
    
    load(filename_guess,'pols','pols_run','vals','vals_run','funs','funs_run','grd_old')
            
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % interpolate on new grid
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    pols = interpolate_on_new_grid( pols,funs,states_no_run,grd,grd_old);
    vals = interpolate_on_new_grid( vals,funs,states_no_run,grd,grd_old);
     
    pols_run = interpolate_on_new_grid( pols_run,funs_run,states_run,grd,grd_old);
    vals_run = interpolate_on_new_grid( vals_run,funs_run,states_run,grd,grd_old);
            
else

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Initial Guess, No Run
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % use the steady state policy functions as initial guess
    
    % policy functions
    pols.K_H_prime = steady.K_H*ones(grd.n_total,1);
    pols.K_S_prime = steady.K_S*ones(grd.n_total,1);           
    pols.phi_S     = steady.phi_S*ones(grd.n_total,1);
    pols.C_H       = steady.C_H*ones(grd.n_total,1);
    pols.D_prime   = steady.D*ones(grd.n_total,1);
    pols.Q         = ones(grd.n_total,1);
    
    pols.R_D_prime = steady.R_D*ones(grd.n_total,1);
    pols.E_R_K_prime = steady.R_K*ones(grd.n_total,1);

    % LoMs
    pols.N_S_prime_n2n = steady.N_S*ones(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.N_S_prime_n2r = steady.N_S*ones(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.x_prime = ones(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.x_D_prime_star_plus = ones(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.x_D_prime_star_minus = ones(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.p_prime = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.p_prime_plus = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.p_prime_minus = zeros(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.K_prime_n2n = steady.K*ones(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.K_prime_n2r = steady.K*ones(grd.n_total,grd.n_Z*grd.n_Xi);
    pols.S_prime = steady.K*ones(grd.n_total,1);
    
    pols.x_prime_star       = pols.x_prime;
    pols.x_D_prime          = pols.x_prime;
    pols.x_D_prime_star     = pols.x_prime;
    pols.x_E_prime          = pols.x_prime;
    pols.x_E_prime_star     = pols.x_prime;
    
    % Value Functions
    vals = struct;
    vals.C_H = pols.C_H;
    vals.V_S = steady.V_S*ones(grd.n_total,1);
    vals.V_H = pols.C_H;
    vals.Q   = ones(grd.n_total,1);
    vals.Y   = pols.C_H;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Initial Guess, Run
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % use the steady state policy functions as initial guess
    pols_run = struct;
    pols_run.K_H_prime      = steady.K*ones(grd.n_total_run,1);
    pols_run.K_prime_r2n        = steady.K*ones(grd.n_total_run,grd.n_Z*grd.n_Xi);
    pols_run.K_prime_r2r        = steady.K*ones(grd.n_total_run,grd.n_Z*grd.n_Xi);
    pols_run.R_D_prime      = steady.R_D*ones(grd.n_total_run,1);
    pols_run.D_prime        = steady.D*ones(grd.n_total_run,1);
    pols_run.N_S_prime      = p.exoInc*steady.K*ones(grd.n_total_run,grd.n_Z*grd.n_Xi);
    pols_run.C_H            = steady.C_H*ones(grd.n_total_run,1);
    pols_run.Q              = ones(grd.n_total_run,1);
    
    vals_run = struct;
    vals_run.C_H            = steady.C_H*ones(grd.n_total_run,1);
    vals_run.V_H            = steady.C_H*ones(grd.n_total_run,1);
    vals_run.Q              = ones(grd.n_total_run,1);
    vals_run.Y              = steady.C_H*ones(grd.n_total_run,1);
end