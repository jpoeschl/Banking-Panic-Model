function TS = monte_carlo_simulation(p,shocks,init,funs,int,int_run,grd,steady)
% simulateModel simulates model time series
%
% Inputs:
%   - p:        struct array containing the parameters
%   - shocks:   struct array containing the shocks
%   - funs:     struct array of interpolation accessories
%   - pols:     struct array for the policy functions
%   - steady:   struct array containing the steady state
%
% Outputs:
%   - TS:       time series structure of the endogenous states

[nPanels,nSimulations] = size(shocks.epsZ);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Preallocation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
seq_S_H_prime       = ones(nPanels, nSimulations);  % choice
seq_S_S_prime       = ones(nPanels, nSimulations);  % choice
seq_S_prime         = ones(nPanels, nSimulations);
seq_D_prime         = ones(nPanels, nSimulations);  % choice
seq_I               = ones(nPanels, nSimulations);  % choice
seq_phi_S           = ones(nPanels, nSimulations);  % choice
seq_O               = zeros(nPanels, nSimulations);  % choice
seq_E_S_prime       = zeros(nPanels, nSimulations);  % choice
seq_V_H             = zeros(nPanels, nSimulations);  % choice
seq_phi_bar         = zeros(nPanels, nSimulations);  % choice
seq_C_H             = zeros(nPanels, nSimulations);  % choice

seq_N_S             = ones(nPanels, nSimulations);  % state 
seq_K               = ones(nPanels, nSimulations);    % state
seq_I_old           = ones(nPanels, nSimulations);    % state
seq_Z               = ones(nPanels, nSimulations);    % state
seq_log_Z           = ones(nPanels, nSimulations);    % state

seq_epsZ            = shocks.epsZ;
seq_epsXi           = shocks.epsXi;

seq_R_D_prime       = ones(nPanels, nSimulations);  % price 
seq_R_K             = ones(nPanels, nSimulations);  % price
seq_R_RF_prime      = ones(nPanels, nSimulations);
seq_Exp_R_K_prime   = ones(nPanels, nSimulations);
seq_Exp_R_E_prime   = ones(nPanels, nSimulations);

seq_Q               = ones(nPanels, nSimulations);  % price, no run
seq_Q_star          = ones(nPanels, nSimulations);  % price, run
seq_q               = ones(nPanels, nSimulations); 
seq_R_E_star_liq    = ones(nPanels, nSimulations);
seq_Exp_dY        = ones(nPanels, nSimulations); 
seq_Std_dY        = ones(nPanels, nSimulations);
seq_Std_dY_low        = ones(nPanels, nSimulations);
seq_Std_dY_high        = ones(nPanels, nSimulations);
seq_q05_dC_H        = ones(nPanels, nSimulations); 
seq_q95_dC_H        = ones(nPanels, nSimulations);

seq_R_K_star        = ones(nPanels, nSimulations);

seq_run             = zeros(nPanels, nSimulations);   %%%%% whether bankrun condition is met in period iii
seq_run_state       = zeros(nPanels, nSimulations);   %%%%% whether period iii is in bankrun
seq_run_persist     = zeros(nPanels, nSimulations);   %%%%% whether a run in last period continues in period iii
seq_run_triggered   = zeros(nPanels, nSimulations);   %%%%% whether a run starts in period iii
seq_x               = ones(nPanels, nSimulations);
seq_x_star          = ones(nPanels, nSimulations);
seq_x_D_star        = ones(nPanels, nSimulations);
seq_x_E_star        = ones(nPanels, nSimulations);
seq_sunspot_prob    = zeros(nPanels, nSimulations);
seq_p               = zeros(nPanels, nSimulations);

seq_E_SDF_1         = zeros(nPanels, nSimulations);
seq_E_SDF_2         = zeros(nPanels, nSimulations);
seq_f_H             = zeros(nPanels, nSimulations);
seq_E_Omega_tilde   = zeros(nPanels, nSimulations);

seq_N_S_n2n   = zeros(nPanels, nSimulations);
seq_N_S_r2n   = zeros(nPanels, nSimulations);

seq_K_n       = zeros(nPanels, nSimulations);
seq_K_r       = zeros(nPanels, nSimulations);

seq_VIX       = zeros(nPanels, nSimulations);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initial Conditions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% - states, no run -
seq_N_S(:,1)            = init.N_S;  % state 
seq_Z(:,1)              = init.logZ;
seq_log_Z(:,1)          = log(seq_Z(:,1));
seq_run_persist(:,1)    = init.run_persist;

for tt = 1: nSimulations 

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % determine whether the run condition is met
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if tt > 1
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % determine the recovery value 
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if grd.n_Xi > 1
            eval_point = [seq_N_S(:, tt-1) seq_log_Z(:,tt-1) ...
                    shocks.epsZ(:,tt) shocks.epsXi(:,tt)];
        else
            eval_point = [seq_N_S(:, tt-1) seq_log_Z(:,tt-1) ...
                shocks.epsZ(:,tt)];
        end
                    
        seq_x(:,tt)         = int.x_D_prime(eval_point);
        seq_x_star(:,tt)    = int.x_D_prime_star(eval_point);
        seq_p(:,tt)         = int.p_prime(eval_point);
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % determine the sunspot probability 
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        seq_sunspot_prob(:,tt) = p.pi_start_sim;
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % determine if a run starts 
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        seq_insolvency = seq_x(:,tt) < 1 &  seq_x_star(:,tt) < 1;
        seq_illiquidity = seq_x(:,tt) >= 1 &  seq_x_star(:,tt) < 1;
        
        seq_run(:,tt) = seq_insolvency.*(shocks.sunspot(:,tt) < seq_sunspot_prob(:,tt)) + ...
            seq_illiquidity.*(shocks.sunspot(:,tt) < seq_sunspot_prob(:,tt));     

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % determine whether the economy is in a bank run
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        A = seq_run(:,tt);  % bankrun condition is met and coordination fails
        B = seq_run_persist(:, tt) == 1; % bankrun continues

        seq_run_state(:,tt) =  1 - (1-A).*(1-B); %%%%% if bankrun condition is met and coordination fails or if bankrun contiunes from last period
        seq_run_triggered(:,tt) = A.*(1-B);

        is_n2n = (1-seq_run_state(:,tt-1)).*(1-seq_run_state(:,tt));
        is_n2r = (1-seq_run_state(:,tt-1)).*seq_run_state(:,tt);
        is_r2n = seq_run_state(:,tt-1).*(1-seq_run_state(:,tt));
        is_r2r = seq_run_state(:,tt-1).*seq_run_state(:,tt);

        seq_N_S(:, tt) = bound(seq_N_S_n2n(:,tt).*is_n2n + ...
                            seq_N_S_r2n(:,tt).*is_r2n, ...
                            p.exoInc*seq_K(:,tt),funs.orig_max(1));

        seq_K(:,tt)    = bound(seq_K_n(:,tt).*(is_n2n + is_r2n) + ...
                            seq_K_r(:,tt).*(is_n2r + is_r2r), ...
                            funs.orig_min(2),funs.orig_max(2));

        seq_Z(:,tt)  = seq_Z(:,tt).*(is_n2n + is_r2n) + ...
                            seq_Z(:,tt).*(is_n2r + is_r2r);

        seq_Q(:,tt)    = seq_Q_star(:,tt).*seq_run_state(:,tt) + ...
                        seq_Q(:,tt).*(1-seq_run_state(:,tt));
                
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % bank run policy functions
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
    eval_point = [seq_log_Z(:,tt)];
    eval_point = eval_point(seq_run_state(:,tt)==1,:);
    
    seq_C_H(seq_run_state(:,tt)==1,tt)              = int_run.C_H(eval_point);
    seq_Q(seq_run_state(:,tt)==1,tt)                = int_run.Q(eval_point);
    seq_S_H_prime(seq_run_state(:,tt)==1,tt)        = steady.K;
    seq_S_S_prime(seq_run_state(:,tt)==1,tt)        = 0;
    seq_R_D_prime(seq_run_state(:,tt)==1,tt)        = int_run.R_D_prime(eval_point);
    seq_R_RF_prime(seq_run_state(:,tt)==1,tt)       = int_run.R_RF_prime(eval_point);
    seq_Exp_R_K_prime(seq_run_state(:,tt)==1,tt)    = int_run.Exp_R_K_prime(eval_point);
    seq_Exp_R_E_prime(seq_run_state(:,tt)==1,tt)    = 0;
    seq_Std_dY(seq_run_state(:,tt)==1,tt)           = int_run.Std_dY(eval_point);
    seq_Std_dY_low(seq_run_state(:,tt)==1,tt)       = int_run.Std_dY_low(eval_point);
    seq_Std_dY_high(seq_run_state(:,tt)==1,tt)      = int_run.Std_dY_high(eval_point);
    seq_VIX(seq_run_state(:,tt)==1,tt)              = int_run.VIX(eval_point);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % no bank run policy functions
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    eval_point = [seq_N_S(:, tt) seq_log_Z(:,tt)];
    eval_point = eval_point(~seq_run_state(:,tt),:);
    
    seq_phi_bar(~seq_run_state(:,tt),tt)        = int.phi_bar(eval_point);
    seq_C_H(~seq_run_state(:,tt),tt)            = int.C_H(eval_point);
    seq_Q(~seq_run_state(:,tt),tt)              = int.Q(eval_point);
    seq_S_H_prime(~seq_run_state(:,tt),tt)      = int.K_H_prime(eval_point);
    seq_S_S_prime(~seq_run_state(:,tt),tt)      = steady.K - int.K_H_prime(eval_point);           
    seq_R_D_prime(~seq_run_state(:,tt),tt)      = int.R_D_prime(eval_point);
    seq_R_RF_prime(~seq_run_state(:,tt),tt)     = int.R_RF_prime(eval_point);
    seq_Exp_R_K_prime(~seq_run_state(:,tt),tt)  = int.Exp_R_K_prime(eval_point);
    seq_Exp_dY(~seq_run_state(:,tt),tt)         = int.Exp_dY(eval_point);
    seq_Std_dY(~seq_run_state(:,tt),tt)         = int.Std_dY(eval_point);
    seq_Std_dY_low(~seq_run_state(:,tt),tt)     = int.Std_dY_low(eval_point);
    seq_Std_dY_high(~seq_run_state(:,tt),tt)    = int.Std_dY_high(eval_point);
    seq_VIX(~seq_run_state(:,tt),tt)            = int.VIX(eval_point);
    seq_E_SDF_1(~seq_run_state(:,tt),tt)        = int.E_SDF_1(eval_point);
    seq_E_SDF_2(~seq_run_state(:,tt),tt)        = int.E_SDF_2(eval_point);
    seq_f_H(~seq_run_state(:,tt),tt)            = int.f_H(eval_point);
    seq_E_Omega_tilde(~seq_run_state(:,tt),tt)  = int.E_Omega_tilde(eval_point);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % other stuff
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    seq_phi_S(:,tt)     = max((seq_S_S_prime(:,tt).*seq_Q(:,tt))./seq_N_S(:,tt),1);
    
    seq_D_prime(:,tt)   = (seq_phi_S(:,tt) - 1).*seq_N_S(:,tt);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % determine the counterfactual liquidation price of capital 
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    eval_point = [seq_log_Z(:,tt)];

    seq_Q_star(:,tt) = int_run.Q(eval_point);

    if tt == nSimulations
        break
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % update the state variables
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    seq_run_persist(:, tt+1) = seq_run_state(:,tt).*(shocks.pi(:,tt+1) < p.pi); %%%%% whether bankrun persists to the next period

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % update the state variables, no run case
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if grd.n_Xi > 1
        eval_point = [seq_N_S(:, tt)  seq_log_Z(:,tt) ...
            shocks.epsZ(:,tt+1) shocks.epsXi(:,tt+1)];
    else
        eval_point = [seq_N_S(:, tt) seq_log_Z(:,tt) ...
            shocks.epsZ(:,tt+1)];
    end
    
    seq_N_S_n2n(:,tt+1) = int.N_S_prime_n2n(eval_point);
    
    if p.linear_Z == 0
        seq_Z(:,tt+1) = exp((1-p.rho_Z)*log(p.mu_Z) + ...
                p.rho_Z*log(seq_Z(:,tt)) + ...
                p.sigma_Z*seq_epsZ(:,tt+1));

        seq_log_Z(:,tt+1) = log(seq_Z(:,tt+1));
    else
        seq_Z(:,tt+1) = (1-p.rho_Z)*p.mu_Z + ...
                p.rho_Z*seq_Z(:,tt) + ...
                p.sigma_Z*seq_epsZ(:,tt+1);

        seq_log_Z(:,tt+1) = seq_Z(:,tt+1);
    end
                
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % update the state variables, run case
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
    seq_N_S_r2n(:,tt+1) = (2-p.sigma_S)*p.exoInc;
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Output
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

TS = struct;

% GDP and Macro Aggregates
TS.C_H          = seq_C_H(:,shocks.burnin+1:end);
TS.K_H_prime    = seq_S_H_prime(:,shocks.burnin+1:end);
TS.K_S_prime    = steady.K - TS.K_H_prime;

% States
TS.N_S          = seq_N_S(:,shocks.burnin+1:end);
TS.Z            = seq_Z(:,shocks.burnin+1:end);
TS.log_Z        = seq_log_Z(:,shocks.burnin+1:end);

% Financial Aggregates
TS.D_prime      = seq_D_prime(:,shocks.burnin+1:end);
TS.phi_S        = seq_phi_S(:,shocks.burnin+1:end);

% Asset Prices
TS.Q                = seq_Q(:,shocks.burnin+1:end);
TS.R_RF_prime       = seq_R_RF_prime(:,shocks.burnin+1:end);
TS.R_D_prime        = seq_R_D_prime(:,shocks.burnin+1:end);
TS.Exp_R_K_prime    = seq_Exp_R_K_prime(:,shocks.burnin+1:end);
TS.R_D_spread        = (seq_R_D_prime(:,shocks.burnin+1:end).^4 - seq_R_RF_prime(:,shocks.burnin+1:end).^4);
TS.Exp_R_K_spread    = (seq_Exp_R_K_prime(:,shocks.burnin+1:end).^4 - seq_R_RF_prime(:,shocks.burnin+1:end).^4);

% Bank Run Stuff
TS.run_starts   = seq_run_triggered(:,shocks.burnin+1:end);
TS.run_state    = seq_run_state(:,shocks.burnin+1:end);
TS.recov        = seq_x_star(:,shocks.burnin+1:end);
% TS.sunspot_prob = seq_sunspot_prob(:,shocks.burnin+1:end);

% recovery values
TS.x_D_star     = seq_x_star(:,shocks.burnin+1:end);
TS.run_prob     = seq_p(:,shocks.burnin+1:end);

seq_Q_minus     = [nan(nPanels,1) seq_Q(:,shocks.burnin+1:end-1)];
seq_R_D         = [nan(nPanels,1) seq_R_D_prime(:,shocks.burnin+1:end-1)];

% Other stuff
TS.run_persists = seq_run_persist(:,shocks.burnin+1:end);
TS.Exp_dC_H     = seq_Exp_dY(:,shocks.burnin+1:end);
TS.Std_dC_H     = seq_Std_dY(:,shocks.burnin+1:end);
TS.R_K_ratio    = seq_R_K_star(:,shocks.burnin+1:end)./seq_R_K(:,shocks.burnin+1:end);
TS.R_K_spread   = seq_R_K(:,shocks.burnin+1:end)./seq_Q_minus - seq_R_D;
TS.Std_dY_low   = seq_Std_dY_low(:,shocks.burnin+1:end);
TS.Std_dY_high  = seq_Std_dY_high(:,shocks.burnin+1:end);
TS.VIX          = seq_VIX(:,shocks.burnin+1:end);
TS.E_SDF_1      = seq_E_SDF_1(:,shocks.burnin+1:end);
TS.E_SDF_2      = seq_E_SDF_2(:,shocks.burnin+1:end);
TS.f_H_Q        = 4*seq_f_H(:,shocks.burnin+1:end)./seq_Q(:,shocks.burnin+1:end);
TS.E_Omega_tilde = seq_E_Omega_tilde(:,shocks.burnin+1:end)./seq_Q(:,shocks.burnin+1:end);
TS.spread_resid = TS.Exp_R_K_spread - TS.f_H_Q;
TS.leverage_resid = TS.phi_S./TS.E_Omega_tilde;

% set bank variables to nans in a run state
TS.run_prob(TS.run_state == 1)      = nan;
TS.K_S_prime(TS.run_state == 1)     = nan;
TS.N_S(TS.run_state == 1)           = nan;
TS.D_prime(TS.run_state == 1)       = nan;
TS.phi_S(TS.run_state == 1)     = nan;
TS.R_D_prime(TS.run_state == 1)  	= nan;
TS.R_D_spread(TS.run_state == 1)    = nan;
TS.recov(TS.run_state == 1)         = nan;
% TS.VIX(TS.run_state == 1)           = nan;
