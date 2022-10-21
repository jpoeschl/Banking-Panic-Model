clear
close all

addpath('./auxiliary_functions')
addpath('./solve_model')
addpath('./simulate_model')
addpath('./auxiliary_functions/Smolyak_Anisotropic_JMMV_2014')
addpath('./auxiliary_functions/CompEcon Toolbox/CEtools')
addpath('./auxiliary_functions/altmany-export_fig-5b3965b')
addpath('./auxiliary_functions/eliduenisch-latexTable-5212622')

load('./Results/log_no_runs_no_cr/Moments.mat')

Stats_no_run = Stats;

load('./Results/log_with_runs_no_cr/Moments.mat')

Stats_with_run = Stats;

load('./Results/log_no_runs_linear_Z/Moments.mat')

Stats_no_run_linear_Z = Stats;

load('./Results/log_with_runs_linear_Z/Moments.mat')

Stats_with_run_linear_Z = Stats;

% nVars = length(Stats.eventStudy.Properties.RowNames);
nVars = 45;
time = -9:30;

var_set = [5 1 3 8 9 19 12 4 11 18 7];
nRows = 4;
nCols = 3;   

fileName = 'IRF_run_vs_no_run';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% get the dynare IRFS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

load('model_dynare_results.mat')

% stack

dynare_irfs = [oo_.irfs.A_a0' oo_.irfs.C_a0' oo_.irfs.S_B_a0' oo_.irfs.phi_bank_a0' oo_.irfs.Q_a0' zeros(size(oo_.irfs.Q_a0))' oo_.irfs.E_R_K_a0' oo_.irfs.N_bar_a0' oo_.irfs.R_D_prime_a0' zeros(size(oo_.irfs.Q_a0))' oo_.irfs.D_a0'];

% scale
dynare_irfs = -0.01/oo_.irfs.A_a0(1)*dynare_irfs;

% add 9 periods before shock
[~,nIRFS] = size(dynare_irfs);

dynare_irfs = [zeros(9,nIRFS); dynare_irfs(1:end-9,:)];

% rescale variables in levels
% dynare_irfs(:,9) = dynare_irfs(:,9)*Stats.Moments.StochSteadyVal(11);

%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Negative Shock IRF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

hf1 = figure;
hf1.Units           = 'centimeters';
hf1.Color           = 'white';
hf1.InnerPosition   = [1 1 21 29.7*0.8];

lineWidth = 2;

count = 1;
for ii = var_set

    subplot(nRows,nCols,count)
    
    hold
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % IRF 1 - Global Model without runs
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    plot(time,100*Stats_no_run.IRF.IRF_negative(ii,:)/100,'LineWidth',lineWidth,'DisplayName','Baseline')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % IRF 1 - Global Model with anticipated runs
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    plot(time,100*Stats_with_run.IRF.IRF_negative(ii,:)/100,':','LineWidth',lineWidth,'DisplayName','Baseline')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % IRF 2 - Perturbation solution
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    plot(time,dynare_irfs(:,count),'--','LineWidth',lineWidth,'DisplayName','Baseline')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Title
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    title(strcat(num2str(count),'.','',Stats.IRF.Properties.RowNames{ii}),'Interpreter','none')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % XLabel
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    xlabel('Time (Quarters)','Interpreter','none')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Line at zero
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    hzero = line([time(1) time(end)],[0 0]);
    hzero.Color = 'r';
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % YLabel
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ylabel(Stats.Format.DataFormat{ii},'Interpreter','Latex') 
    
    count = count + 1;
    
end

hl = legend('Global Solution, No Runs','Global Solution, Anti. Runs','Dynare');
hl.Location = 'SouthEast';
% hl.Orientation = 'horizontal';
% hl.Position = [0.377705572098908,0.034896863030736,0.247162669859498,0.02227171439105];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Export
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

export_fig(strcat(fileName),'-pdf')

%% compare policy functions

load('./Results/log_no_runs_no_cr/Results.mat')

int_no_run = interpolate_on_rect_grid(funs,pols,grd);

int_no_run_star = interpolate_on_rect_grid(funs_run,pols_run,grd);

load('./Results/log_with_runs_no_cr/Results.mat')

int_with_run = interpolate_on_rect_grid(funs,pols,grd);

int_with_run_star = interpolate_on_rect_grid(funs_run,pols_run,grd);

var_names = fieldnames(int_with_run);

nVars = length(var_names);

fileName = 'PolicyFunctions_GlobalSolution';

uncondStd = sqrt(p.sigma_Z^2/(1-p.rho_Z^2));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Policies as function of bank net worth and productivity
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

n_N = size(int_no_run.K_H_prime.Values,1);

pols_N = zeros(n_N,nVars);

N_S_vals1 = linspace(0.01*steady.N_S,2*steady.N_S,250);
Z_vals1 = log(p.mu_Z);

N_S_vals2 = steady.N_S;
Z_vals2 = linspace(log(p.mu_Z)-4*uncondStd,log(p.mu_Z)+4*uncondStd,250);

iter = 1;

hf1 = figure;
hf1.Units           = 'centimeters';
hf1.Color           = 'white';
hf1.InnerPosition   = [1 1 21 29.7*0.8];

for ii = [15 2 5 6]
    
    current_var = var_names{ii};
    
    eval(strcat('var_vals_1 = int_no_run.',current_var,';'))  
    eval(strcat('var_vals_2 = int_with_run.',current_var,';')) 
    
    for jj = 1:2
    
    % as a function of N_S
    subplot(4,2,iter)
    
    if jj == 1
        
        if ndims(var_vals_1.Values) == 2
            plot(N_S_vals1,squeeze(var_vals_1({N_S_vals1,Z_vals1})));
            hold
            plot(N_S_vals1,squeeze(var_vals_2({N_S_vals1,Z_vals1})));
        else
            plot(N_S_vals1,squeeze(var_vals_1({N_S_vals1,Z_vals1,0})));
            hold
            plot(N_S_vals1,squeeze(var_vals_2({N_S_vals1,Z_vals1,0})));
        end
        
        yLim = ylim;

        hl1 = line(Stats_no_run.Moments.StochSteadyVal(4)*ones(1,2),yLim);
        hl1.Color = [0, 0.4470, 0.7410];
        
        hl2 = line(Stats_with_run.Moments.StochSteadyVal(4)*ones(1,2),yLim);
        hl2.Color = [0.8500, 0.3250, 0.0980];

        ylim(yLim)
        
        xlabel('N^B')
        
        xlim([N_S_vals1(1) N_S_vals1(end)])
    else
        if ndims(var_vals_1.Values) == 2
            plot(exp(Z_vals2),squeeze(var_vals_1({N_S_vals2,Z_vals2})));
            hold
            plot(exp(Z_vals2),squeeze(var_vals_2({N_S_vals2,Z_vals2})));
        else
            plot(exp(Z_vals2),squeeze(var_vals_1({N_S_vals2,Z_vals2,0})));
            hold
            plot(exp(Z_vals2),squeeze(var_vals_2({N_S_vals2,Z_vals2,0})));
        end
        
        yLim = ylim;
            
        hl = line(p.mu_Z*ones(1,2),yLim);
        hl.Color = 'r';

        ylim(yLim)
        
        xlabel('Z')
        
        xlim([min(exp(Z_vals2)) max(exp(Z_vals2))])
    end
    
    title(current_var,'Interpreter','none')

    
    iter = iter + 1;
    
    end
        
end

legend('No Run','Run')

savefig(fileName)
export_fig(strcat(fileName),'-pdf')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Policies as function of bank net worth and productivity
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

var_names = fieldnames(int_with_run_star);

n_N = size(int_no_run_star.Q.Values,1);

pols_N = zeros(n_N,nVars);

N_S_vals1 = linspace(0.5*steady.N_S,1.5*steady.N_S,50);
Z_vals1 = log(p.mu_Z);

N_S_vals2 = steady.N_S;
Z_vals2 = linspace(log(p.mu_Z)-3*uncondStd,log(p.mu_Z)+3*uncondStd,50);

iter = 1;

hf1 = figure;
hf1.Units           = 'centimeters';
hf1.Color           = 'white';
hf1.InnerPosition   = [1 1 21 29.7*0.25];

for ii = [3 6]
    
    current_var = var_names{ii};
    
    eval(strcat('var_vals_1 = int_no_run_star.',current_var,';'))  
    eval(strcat('var_vals_2 = int_with_run_star.',current_var,';')) 
        
    % as a function of N_S
    subplot(1,2,iter)
    
    if ndims(var_vals_1.Values) == 2
        plot(exp(Z_vals2),squeeze(var_vals_1({Z_vals2})));
        hold
        plot(exp(Z_vals2),squeeze(var_vals_2({Z_vals2})));
    else
        plot(exp(Z_vals2),squeeze(var_vals_1({Z_vals2,0})));
        hold
        plot(exp(Z_vals2),squeeze(var_vals_2({Z_vals2,0})));
    end

    yLim = ylim;

    hl = line(p.mu_Z*ones(1,2),yLim);
    hl.Color = 'r';

    ylim(yLim)

    xlabel('Z')

    xlim([min(exp(Z_vals2)) max(exp(Z_vals2))])
    
    title(current_var,'Interpreter','none')

    
    iter = iter + 1;
            
end

legend('No Run','Run')

savefig(fileName)
export_fig(strcat(fileName,'_run'),'-pdf')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Table: deterministic vs stochastic steady state
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

epsVal = 1e-3;

SSS_with_run = Stats_with_run.Moments.StochSteadyVal;
SSS_no_run = Stats_no_run.Moments.StochSteadyVal;
SSS_no_run_linear_Z = Stats_no_run_linear_Z.Moments.StochSteadyVal;
SSS_with_run_linear_Z = Stats_with_run_linear_Z.Moments.StochSteadyVal;


tableVals1 = [steady.Q steady.R_D steady.R_K steady.K_H steady.K_S steady.K steady.D steady.N_S steady.C_H steady.phi_S];
tableVals2 = [SSS_with_run(9) SSS_with_run(11) SSS_with_run(12) SSS_with_run(2) SSS_with_run(3) SSS_with_run(2)+SSS_with_run(3) SSS_with_run(7) SSS_with_run(4) SSS_with_run(1) SSS_with_run(8)];
tableVals3 = [SSS_no_run(9) SSS_no_run(11) SSS_no_run(12) SSS_no_run(2) SSS_no_run(3) SSS_no_run(2)+SSS_no_run(3) SSS_no_run(7) SSS_no_run(4) SSS_no_run(1) SSS_no_run(8)];
tableVals4 = [SSS_no_run_linear_Z(9) SSS_no_run_linear_Z(11) SSS_no_run_linear_Z(12) SSS_no_run_linear_Z(2) SSS_no_run_linear_Z(3) SSS_no_run_linear_Z(2)+SSS_no_run_linear_Z(3) SSS_no_run_linear_Z(7) SSS_no_run_linear_Z(4) SSS_no_run_linear_Z(1) SSS_no_run_linear_Z(8)];
tableVals5 = [SSS_with_run_linear_Z(9) SSS_with_run_linear_Z(11) SSS_with_run_linear_Z(12) SSS_with_run_linear_Z(2) SSS_with_run_linear_Z(3) SSS_with_run_linear_Z(2)+SSS_with_run_linear_Z(3) SSS_with_run_linear_Z(7) SSS_with_run_linear_Z(4) SSS_with_run_linear_Z(1) SSS_with_run_linear_Z(8)];

tableNames = {'$Q$','$R^D$','$R^K$','$K^H$','$K^B$','$K$','$D$','$N^B$','$C^H$','$\phi$'};

tt = table(tableVals1',tableVals3',tableVals4',tableVals2',tableVals5','RowNames',tableNames','VariableNames',{'DSS','SSS, no runs','SSS, no runs, linear Z','SSS, with runs','SSS, with runs, linear Z'});

input                       = struct;
input.dataFormat            = {'%.3f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lrrr';
input.data                  = tt;
input.tableRowLabels        = tt.Properties.RowNames;
input.tableColLabels        = tt.Properties.VariableNames;
input.tableCaption          = 'Steady State Comparison';
input.tableLabel            = 'table_deterministic_steady_state';
output                      = latexTable(input);
fid=fopen('Tables/table_deterministic_steady_state.tex','w');
[nrows,~] = size(output);
for row = 1:nrows
fprintf(fid,'%s\n',output{row,:});
end
fclose(fid);

%% table: values and derivatives at the steady state

solution_name = 'no_run';

% no run policies
policy_var_names = {'N_S_prime_n2n','K_S_prime','Q','R_D_prime'};
nPolicies = length(policy_var_names);

state_var_names = {'$N^B$','$Z$','$\epsilon''$'};
nStates = length(state_var_names);

epsVal = 1e-2;

eval(sprintf('sss_vars = [Stats_%s.Moments.StochSteadyVal(4) log(p.mu_Z)];',solution_name));

% derivatives with respect to N_S, Z and epsilon
for pp = 1:nPolicies
    
   eval(sprintf('pol_select = int_%s.%s;',solution_name,policy_var_names{pp}))
   
   if ndims(pol_select.Values) == 3

      sss_ext = [sss_vars 0];
      
   elseif ndims(pol_select.Values) == 2
       
       sss_ext = sss_vars;

   end    
   
   Pol_SSS(pp,1) = pol_select(sss_ext);
    
   for ss = 1:nStates
      
      if ss <= ndims(pol_select.Values)
       
          unitVec = zeros(size(sss_ext));
          unitVec(ss) = 1;

          sss_vars_plus = sss_ext + epsVal*unitVec;
          sss_vars_minus = sss_ext - epsVal*unitVec;

          dPol_dState(pp,ss) = (pol_select(sss_vars_plus) - pol_select(sss_vars_minus))/(2*epsVal);   
          
      else
          
          dPol_dState(pp,ss) = nan;
          
      end
       
   end
    
end

% nrun policies
policy_var_names = {'Q','R_D_prime'};
nPolicies = length(policy_var_names);

state_var_names = {'Z'};
nStates = length(state_var_names);

epsVal = 1e-2;

sss_vars = log(p.mu_Z);

for pp = 1:nPolicies
    
   eval(sprintf('pol_select = int_%s_star.%s;',solution_name,policy_var_names{pp}))
   
   if ndims(pol_select.Values) == 3

      sss_ext = [sss_vars 0];

   elseif ndims(pol_select.Values) == 2
       
       sss_ext = sss_vars;

   end    
   
   Pol_SSS_star(pp,1) = pol_select(sss_ext);
    
   for ss = 1:nStates
       
      unitVec = zeros(size(sss_ext));
      unitVec(ss) = 1;
       
      sss_vars_plus = sss_ext + epsVal*unitVec;
      sss_vars_minus = sss_ext - epsVal*unitVec;
      
      dPol_dState_star(pp,ss) = (pol_select(sss_vars_plus) - pol_select(sss_vars_minus))/(2*epsVal);      
       
   end
    
end

collect_column_names = {'$f$','$df/dN_S$','$df/dZ$','$df/d\epsilon''$'};
collect_row_names = {'$N_S''$','$K_S''$','$Q$','$R_D''$','$Q^*$','$R_D^{*''}$'};

tt = table([Pol_SSS; Pol_SSS_star], ...
    [dPol_dState(:,1); nan(nPolicies,1)], ...
    [dPol_dState(:,2); dPol_dState_star(:,1)], ...
    [dPol_dState(:,3); nan(nPolicies,1)]/p.sigma_Z, ...
    'RowNames',collect_row_names, ...
    'VariableNames',collect_column_names);

tt_name = sprintf('Tables/table_derivatives_%s.tex',solution_name);

input                       = struct;
input.dataFormat            = {'%.4f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lrrrr';
input.data                  = tt;
input.tableRowLabels        = tt.Properties.RowNames;
input.tableColLabels        = tt.Properties.VariableNames;
if strcmp(solution_name,'with_run') == 1
    input.tableCaption          = 'Policy functions and derivatives of policy functions evaluated at the stochastic steady state, model with anticipated runs.';
else
   input.tableCaption          = 'Policy functions and derivatives of policy functions evaluated at the stochastic steady state, model with unanticipated runs.';
end
input.tableLabel            = sprintf('table_policies_%s',solution_name);
output                      = latexTable(input);
fid=fopen(tt_name,'w');
[nrows,~] = size(output);
for row = 1:nrows
fprintf(fid,'%s\n',output{row,:});
end
fclose(fid);