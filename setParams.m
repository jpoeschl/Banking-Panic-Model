function p = setParams(pref,run,reg)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Baseline
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
p = struct;

% Technology
p.mu_Z      = 0.0126;                   % Mean, Productivity
p.rho_Z     = 0.95;                     % Persistence, Productivity
p.sigma_Z   = 0.01;                      % Volatility,  Productivity

% Households
p.beta      = 0.99;                     % Household Discount Factor
p.gamma     = 1;                        % Risk Aversion
p.sigma     = 1;                        % IES
p.W         = 0.045;                    % Household Endowment

% Financial sector
p.eta_H     = 0.01;                    % Household Managerial Cost
p.zeta_H    = 0.065;                     % Household Managerial Cost
p.sigma_S   = 0.05;                     % Bank Exit Probability
p.psi       = 0.19;                     % Divertable Asset Share, Banks
p.exoInc    = 0.0011;                   % Bankers Endowment

% Financial crises
run_prob = 0.0965;

p.eps = 1e-3;                           % numerical differentiation
p.Omega_S_bar = 75;
p.MIT_shock = 0;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% export the parameters as table
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

parVals = [p.mu_Z p.rho_Z p.sigma_Z p.beta p.W p.eta_H p.zeta_H p.sigma_S p.psi p.exoInc/p.sigma_S];

parNames = {'$\mu^Z$','$\rho^Z$','$\sigma^Z$','$\beta$','$W^H$','$\alpha$','$\zeta$','$\sigma$','$\psi$','$W^B$'};

tt = table(parVals','RowNames',parNames','VariableNames',{'Value'});

input                       = struct;
input.dataFormat            = {'%.3f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lr';
input.data                  = tt;
input.tableRowLabels        = tt.Properties.RowNames;
input.tableColLabels        = tt.Properties.VariableNames;
input.tableCaption          = 'Parameter values';
input.tableLabel            = 'table_parameter_values';
output                      = latexTable(input);
fid=fopen('Tables/table_parameter_values.tex','w');
[nrows,~] = size(output);
for row = 1:nrows
fprintf(fid,'%s\n',output{row,:});
end
fclose(fid);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Model Variants
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if strcmp(run,'with_runs') == 1
    p.pi_start      = run_prob;
    p.pi_start_sim  = run_prob;
    p.pi            = 0;                    % Probability of Bank Run Continuing
elseif strcmp(run,'no_runs') == 1
    p.pi_start      = 0;
    p.pi_start_sim  = 0;
    p.pi            = 12/13;
elseif strcmp(run,'unanticipated_runs') == 1
    p.pi_start      = 0;
    p.pi_start_sim  = run_prob;
    p.pi            = 0;
elseif strcmp(run,'one_period_runs') == 1
    p.pi_start      = run_prob;
    p.pi_start_sim  = run_prob;
    p.pi            = 0;  
elseif strcmp(run,'one_period_run_exp') == 1
    p.pi_start      = run_prob;
    p.pi_start_sim  = 0;
    p.pi            = 0; 
end

if strcmp(pref,'EZ') == 1 
    p.sigma     = 0.7716;     % inverse of HH IES
    p.gamma     = 10.5328;
elseif strcmp(pref,'CRRA') == 1
    p.sigma     = 2;
    p.gamma     = 2;
elseif strcmp(pref,'EZ_low_IES') == 1
    p.gamma     = 10;
    p.sigma     = 2;
elseif strcmp(pref,'EZ_low_RA') == 1
    p.gamma     = 2;
    p.sigma     = 0.5;
elseif strcmp(pref,'log') == 1
    p.gamma     = 1;
    p.sigma     = 1;
end

if strcmp(reg,'linear_Z') == 1
    
   p.linear_Z = 1;
   p.sigma_Z   = 0.01*p.mu_Z;
   
else
    
   p.linear_Z = 0; 
    
end

if strcmp(reg,'no_cr') == 1
    p.phi_bar       = inf;
    p.tau           = 0;
    p.ccyb_alt      = 0;
    p.phi_min       = 0;
elseif strcmp(reg,'with_ccyb') == 1
    p.phi_bar       = 1;
    p.tau           = -1;
    p.ccyb_alt      = 0;
    p.phi_min       = 1/0.125;
elseif strcmp(reg,'with_ccyb_alt') == 1
    p.phi_bar       = 1;
    p.tau           = 1.01;
    p.ccyb_alt      = 1;
    p.phi_min       = 0;
end

