function [Stats,TS,int] = ...
    simulateModel(pols,vals,funs,pols_run,vals_run,funs_run,p,steady,steady_stoch,opt,grd)

rng(opt.seed)

Stats = struct;

filename_baseline = strcat('./Results/',opt.pref{1});

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Interpolate policy functions on a rectangular grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

int = interpolate_on_rect_grid(funs,pols,grd);

int_run = interpolate_on_rect_grid(funs_run,pols_run,grd);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Compute the stochastic steady state
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nBurnin = 1000; 
nSimulations = nBurnin + 1;  % number of simulated periods 
nEconomies = 1; %%%%% number of simulations for each capital requirement level

seq_epsZ = zeros(nEconomies,nSimulations);
seq_epsXi = zeros(nEconomies,nSimulations);

shocks_SSS.epsZ     = seq_epsZ;
shocks_SSS.epsXi    = seq_epsXi;
shocks_SSS.sunspot  = ones(nEconomies,nSimulations);
shocks_SSS.pi       = zeros(nEconomies,nSimulations);
shocks_SSS.burnin   = nBurnin;

init_SSS            = struct;
init_SSS.N_S        = ones(nEconomies,1)*steady_stoch.N_S;
init_SSS.run_persist = zeros(nEconomies,1);
init_SSS.logZ       = ones(nEconomies,1)*p.mu_Z;

TS_SSS = monte_carlo_simulation(p,shocks_SSS,init_SSS,funs,int,int_run,grd,steady);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Some general objects
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fieldNames    = fieldnames(TS_SSS);
nVars       = length(fieldNames);

varVals = cell(nVars,1);

pct_dev_set = 1:nVars;

lvl_dev_set = [];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Extract variable names from the struct
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fieldNames    = fieldnames(TS_SSS);
nVars       = length(fieldNames);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stochastic Steady State
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

StochSteadyVal = zeros(nVars,1);

for ii = 1:nVars
    
    currentField = strcat('TS_SSS.',fieldNames{ii});
   
    eval(strcat('StochSteadyVal(ii) = ',currentField,';'))
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Data format
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

DataFormat = cell(nVars,1);

for ii = 1:nVars
    if ismember(ii,pct_dev_set)
        DataFormat{ii} = ('\% $\Delta$ from SS');
    elseif ismember(ii,lvl_dev_set)
        DataFormat{ii} = ('$\Delta$ from SS (p.p.)');
    else
        DataFormat{ii} = ('Level');
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Impulse Responses
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if opt.computeIRF == 1
    
    shockSize = 1;
    
    nBurnin = 1000; 
    nSimulations = nBurnin + 40;  % number of simulated periods 
    tShock1 = 10;
    tShock2 = 20;
    if opt.GIRF == 1
        nEconomies = opt.nEconomies; %%%%% number of simulations for each capital requirement level
    else
        nEconomies = 1; %%%%% number of simulations for each capital requirement level
    end
    
    
    shocks.pi       = zeros(nEconomies,nSimulations);
    shocks.burnin   = nBurnin;
    
    init            = struct;
    init.N_S        = ones(nEconomies,1)*steady_stoch.N_S;
    init.run_persist = zeros(nEconomies,1);
    init.logZ       = ones(nEconomies,1)*p.mu_Z;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Compute the (G)IRF to a negative one-std shock
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if opt.GIRF == 1
        seq_epsZ = randn(nEconomies,nSimulations);
        seq_epsXi = randn(nEconomies,nSimulations);
    else
        seq_epsZ = zeros(nEconomies,nSimulations);
        seq_epsXi = zeros(nEconomies,nSimulations);
    end

    seq_epsZ(:,nBurnin+tShock1) = - shockSize;
    
    shocks.sunspot  = ones(nEconomies,nSimulations);
    shocks.epsZ     = seq_epsZ;
    shocks.epsXi    = seq_epsXi;   

    TS_IRF = monte_carlo_simulation(p,shocks,init,funs,int,int_run,grd,steady);

    for ii = 1:nVars

        currentField = strcat('TS_IRF.',fieldNames{ii});

        eval(strcat('varVals{ii} = ',currentField,';'))

    end

    for ii = pct_dev_set
        InitialVal = mean(varVals{ii}(:,1),'omitnan');
        varVals{ii} = sign(StochSteadyVal(ii))*(varVals{ii} - InitialVal)/InitialVal;
    end

    for ii = lvl_dev_set
        InitialVal = mean(varVals{ii}(:,1),'omitnan');
        varVals{ii} = (varVals{ii} - InitialVal);
    end

    IRF_negative = zeros(nVars,nSimulations-nBurnin);

    for ii = 1:nVars

        IRF_negative(ii,:) = mean(varVals{ii},1,'omitnan');

    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Compute the (G)IRF to a large negative shock followed by a run
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
    if opt.GIRF == 1
        seq_epsZ = randn(nEconomies,nSimulations);
        seq_epsXi = randn(nEconomies,nSimulations);
    else
        seq_epsZ = zeros(nEconomies,nSimulations);
        seq_epsXi = zeros(nEconomies,nSimulations);
    end

    seq_epsZ(:,nBurnin+tShock1) = - 2.55*shockSize;
    
    shocks.sunspot  = ones(nEconomies,nSimulations);
    shocks.sunspot(1,nBurnin+tShock1) = 0;
    shocks.epsZ     = seq_epsZ;
    shocks.epsXi    = seq_epsXi;   

    TS_IRF = monte_carlo_simulation(p,shocks,init,funs,int,int_run,grd,steady);

    for ii = 1:nVars

        currentField = strcat('TS_IRF.',fieldNames{ii});

        eval(strcat('varVals{ii} = ',currentField,';'))

    end

    for ii = pct_dev_set
        InitialVal = mean(varVals{ii}(:,1),'omitnan');
        varVals{ii} = sign(StochSteadyVal(ii))*(varVals{ii} - InitialVal)/InitialVal;
    end

    for ii = lvl_dev_set
        InitialVal = mean(varVals{ii}(:,1),'omitnan');
        varVals{ii} = (varVals{ii} - InitialVal);
    end

    IRF_run = zeros(nVars,nSimulations-nBurnin);

    for ii = 1:nVars

        IRF_run(ii,:) = mean(varVals{ii},1,'omitnan');

    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Compute the (G)IRF to the same negative shock followed by no run
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
    if opt.GIRF == 1
        seq_epsZ = randn(nEconomies,nSimulations);
        seq_epsXi = randn(nEconomies,nSimulations);
    else
        seq_epsZ = zeros(nEconomies,nSimulations);
        seq_epsXi = zeros(nEconomies,nSimulations);
    end

    seq_epsZ(:,nBurnin+tShock1) = - 2.55*shockSize;
    
    shocks.sunspot  = ones(nEconomies,nSimulations);
    shocks.epsZ     = seq_epsZ;
    shocks.epsXi    = seq_epsXi;   

    TS_IRF = monte_carlo_simulation(p,shocks,init,funs,int,int_run,grd,steady);

    for ii = 1:nVars

        currentField = strcat('TS_IRF.',fieldNames{ii});

        eval(strcat('varVals{ii} = ',currentField,';'))

    end

    for ii = pct_dev_set
        InitialVal = mean(varVals{ii}(:,1),'omitnan');
        varVals{ii} = sign(StochSteadyVal(ii))*(varVals{ii} - InitialVal)/InitialVal;
    end

    for ii = lvl_dev_set
        InitialVal = mean(varVals{ii}(:,1),'omitnan');
        varVals{ii} = (varVals{ii} - InitialVal);
    end

    IRF_no_run = zeros(nVars,nSimulations-nBurnin);

    for ii = 1:nVars

        IRF_no_run(ii,:) = mean(varVals{ii},1,'omitnan');

    end
    
else
    
    IRF_negative = nan(nVars,nSimulations-nBurnin);
    IRF_run = nan(nVars,nSimulations-nBurnin);
    IRF_no_run = nan(nVars,nSimulations-nBurnin);
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% set simulation parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nBurnin = 1000; 
nSimulations = nBurnin + 1000;  % number of simulated periods 
nEconomies = opt.nEconomies; %%%%% number of simulations for each capital requirement level

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% draw shocks
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
seq_epsZ = randn(nEconomies,nSimulations);
seq_epsXi = randn(nEconomies,nSimulations);

shocks.epsZ     = seq_epsZ;
shocks.epsXi    = seq_epsXi;
shocks.sunspot  = rand(nEconomies,nSimulations);
shocks.pi       = rand(nEconomies,nSimulations);
shocks.burnin   = nBurnin;

init            = struct;
init.N_S        = ones(nEconomies,1)*steady_stoch.N_S;
init.run_persist = zeros(nEconomies,1);
init.logZ       = ones(nEconomies,1)*p.mu_Z;

TS = monte_carlo_simulation(p,shocks,init,funs,int,int_run,grd,steady);

%% Simulation Boundaries
% check the simulation boundaries

RowNames = {'N_S','Z'};

Min_Sim = [min(vec(TS.N_S)); min(vec(TS.log_Z))];
Min_Solu = funs.orig_min';

freq_below_lower = 100*[mean(vec(TS.N_S) <= funs.orig_min(1)); ...
    mean(vec(TS.log_Z) <= funs.orig_min(2));];

Max_Sim = [max(vec(TS.N_S)); max(vec(TS.log_Z))];
Max_Solu = funs.orig_max';

freq_above_upper = 100*[mean(vec(TS.N_S) >= funs.orig_max(1)); ...
    mean(vec(TS.log_Z) >= funs.orig_max(2));];

Stats.SS_Bounds  = table(Min_Sim,Min_Solu,freq_below_lower,Max_Sim,Max_Solu,freq_above_upper,'RowNames',RowNames);
display(Stats.SS_Bounds)

%% Statistics

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Extract time series from the struct
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

varVals = cell(nVars,1);

for ii = 1:nVars
    
    currentField = strcat('TS.',fieldNames{ii});
   
    eval(strcat('varVals{ii} = ',currentField,';'))
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Mean
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

MeanVal = zeros(nVars,1);

for ii = 1:nVars
    MeanVal(ii) = mean(vec(varVals{ii}),'omitnan');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% StDev, Levels
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

StDev_LvL = zeros(nVars,1);

for ii = 1:nVars
    StDev_LvL(ii) = std(vec(varVals{ii}),'omitnan');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Conditional means in the tails
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

twoStDevVal = MeanVal - 2*StDev_LvL;

Mean_2StDev = zeros(nVars,1);

for ii = 1:nVars
    Mean_2StDev(ii) = mean(vec(varVals{ii}(varVals{ii} < twoStDevVal(ii))),'omitnan');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Probability of the tails
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Pr_2StDev = zeros(nVars,1);

for ii = 1:nVars
    Pr_2StDev(ii) = mean(vec(varVals{ii} < twoStDevVal(ii)),'omitnan');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Percentage deviations from stochastic steady state (not for spreads)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for ii = pct_dev_set
    varVals{ii} = sign(StochSteadyVal(ii))*(varVals{ii} - StochSteadyVal(ii))/StochSteadyVal(ii);
end

for ii = lvl_dev_set
    varVals{ii} = (varVals{ii} - StochSteadyVal(ii));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Volatilites
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

StDev = zeros(nVars,1);

for ii = 1:nVars
    StDev(ii) = std(vec(varVals{ii}),'omitnan');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Correlations with GDP / capital quality shock
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

CorrWithGDP = zeros(nVars,1);

for ii = 1:nVars
    CorrWithGDP(ii) = corr(vec(varVals{1}),vec(varVals{ii}),'rows','complete');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Auto-Correlations
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

AutoCorr = zeros(nVars,1);

for ii = 1:nVars
    x1 = vec(varVals{ii}(:,2:end)');
    x2 = vec(varVals{ii}(:,1:end-1)');

    AutoCorr(ii) = corr(x1,x2,'rows','complete');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Event study
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tStart = 100;
tStop  = 20;

% locate all runs
[runN,runT] = find(TS.run_starts == 1);

if ~isempty(runN)

    runN = runN(runT > tStart & runT <= nSimulations-nBurnin-tStop);
    runT = runT(runT > tStart & runT <= nSimulations-nBurnin-tStop);

    nRuns = size(runN,1);
 
    no_prior_run = ones(nRuns,1);
    
    for tt = 1:nRuns
        for xx = 1:tStart
            no_prior_run(tt) = no_prior_run(tt) == 1 & TS.run_state(runN(tt),runT(tt)-xx) == 0;
        end
    end

    runN = runN(no_prior_run == 1);
    runT = runT(no_prior_run == 1);
    nRuns = size(runN,1);

    % put all run time events in a sequence

    allRuns = zeros(nRuns,tStart+tStop+1);
    avgRun = zeros(length(RowNames),tStart+tStop+1);
    q05_run = zeros(length(RowNames),tStart+tStop+1);
    q95_run = zeros(length(RowNames),tStart+tStop+1);
    
    for ii = 1:nVars
        for tt = 1:nRuns

            allRuns(tt,:,ii) = varVals{ii}(runN(tt),runT(tt)-tStart:runT(tt)+tStop);

        end

    avgRun(ii,:) = 100*mean(allRuns(:,:,ii),1,'omitnan');
    q05_run(ii,:) = 100*quantile(allRuns(:,:,ii),0.05,1);
    q95_run(ii,:) = 100*quantile(allRuns(:,:,ii),0.95,1);
    end

    
else
    
    avgRun = nan(length(fieldNames),tStart+tStop+1);
    q05_run = nan(length(fieldNames),tStart+tStop+1);
    q95_run = nan(length(fieldNames),tStart+tStop+1);
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Output
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Stats.eventStudy = table(avgRun,'RowNames',fieldNames);
Stats.eventStudy_q05 = table(q05_run,'RowNames',fieldNames);
Stats.eventStudy_q95 = table(q95_run,'RowNames',fieldNames);

Stats.Moments = table(StochSteadyVal,MeanVal,StDev,CorrWithGDP,AutoCorr,Mean_2StDev,Pr_2StDev,'RowNames',fieldNames);
Stats.Format  = table(DataFormat,'RowNames',fieldNames);
Stats.IRF     = table(IRF_negative,IRF_run,IRF_no_run,'RowNames',fieldNames);

save(strcat('./Results/Moments.mat'),'Stats')
