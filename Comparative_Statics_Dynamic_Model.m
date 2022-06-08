clear

%% Specify which versions to compare

% TABLE 5
opt.pref        = {'EZ'};
opt.run         = {'with_runs'};
opt.reg         = {'no_cr','with_ccyb'};

% TABLE 4
% opt.pref        = {'EZ'};
% opt.run         = {'with_runs','no_runs'};
% opt.reg         = {'no_cr'};

% TABLE 3
% opt.pref        = {'EZ'};
% opt.run         = {'with_runs'};
% opt.reg         = {'no_cr'};

%% Some technical stuff

nPref = length(opt.pref);
nRun = length(opt.run);
nReg = length(opt.reg);

[ndReg,ndRun,ndPref] = ndgrid(1:nReg,1:nRun,1:nPref);

iPref   = vec(ndPref);
iRun    = vec(ndRun);
iReg    = vec(ndReg);

nModel = nPref*nRun*nReg;

%% Load results, store in a struct

modelname = cell(nModel,1);

Comparative_Statics = struct;

% trimfun = @(Val) strtrim(cellstr(num2str(Val,'%.3f')));
trimfun = @(Val) Val;

for xx = 1:nModel

    p = setParams(opt.pref{iPref(xx)}, ...
            opt.run{iRun(xx)}, ...
            opt.reg{iReg(xx)});
        
    modelname{xx} = strcat(opt.pref{iPref(xx)},'_', ...
        opt.run{iRun(xx)},'_', ...
        opt.reg{iReg(xx)});

    pathname = strcat('./Results/',modelname{xx});

    filename_simulation = strcat(pathname,'/Moments.mat');
    
    load(filename_simulation,'Stats')
    
    Comparative_Statics.StochSteadyVal(:,xx)    = table(trimfun(Stats.Moments.StochSteadyVal));
    Comparative_Statics.MeanVal(:,xx)           = table(trimfun(Stats.Moments.MeanVal));
    Comparative_Statics.StDev(:,xx)             = table(trimfun(Stats.Moments.StDev));
    Comparative_Statics.CorrWithGDP(:,xx)       = table(trimfun(Stats.Moments.CorrWithGDP));
    Comparative_Statics.Mean_2StDev(:,xx)       = table(trimfun(Stats.Moments.Mean_2StDev));
    Comparative_Statics.Pr_2StDev(:,xx)         = table(trimfun(Stats.Moments.Pr_2StDev));        
    
end

Comparative_Statics.StochSteadyVal.Properties.VariableNames  = modelname;
Comparative_Statics.MeanVal.Properties.VariableNames         = modelname;
Comparative_Statics.StDev.Properties.VariableNames           = modelname;
Comparative_Statics.CorrWithGDP.Properties.VariableNames     = modelname;
Comparative_Statics.Mean_2StDev.Properties.VariableNames     = modelname;
Comparative_Statics.Pr_2StDev.Properties.VariableNames       = modelname;

Comparative_Statics.StochSteadyVal.Properties.RowNames  = Stats.Moments.Properties.RowNames;
Comparative_Statics.MeanVal.Properties.RowNames         = Stats.Moments.Properties.RowNames;
Comparative_Statics.StDev.Properties.RowNames           = Stats.Moments.Properties.RowNames;
Comparative_Statics.CorrWithGDP.Properties.RowNames     = Stats.Moments.Properties.RowNames;
Comparative_Statics.Mean_2StDev.Properties.RowNames     = Stats.Moments.Properties.RowNames;
Comparative_Statics.Pr_2StDev.Properties.RowNames       = Stats.Moments.Properties.RowNames;

%%

rowLabels = {
    'Output (\%)', ...
    'Consumption (\%)', ...
    'Investment (\%)', ...
    'Bank Credit Spread (\% p.a.)', ...
    'Firm Credit Spread (\% p.a.)'};

columnLabels = {'Data','Model'};

t2007q1 = 94;
t2007q4 = 97;
t2008q4 = 101;
t2009q1 = 102;
t2009q2 = 103;

PeakToTrough_model = [Stats.eventStudy.avgRun(1,t2009q2) - Stats.eventStudy.avgRun(1,t2007q4); ...
    Stats.eventStudy.avgRun(2,t2009q2) - Stats.eventStudy.avgRun(2,t2007q4); ...
    Stats.eventStudy.avgRun(3,t2009q2) - Stats.eventStudy.avgRun(3,t2007q4); ...
    (Stats.eventStudy.avgRun(18,t2009q1) - Stats.eventStudy.avgRun(18,t2007q1)); ...
    (Stats.eventStudy.avgRun(19,t2008q4) - Stats.eventStudy.avgRun(19,t2007q1)); ...
    ];

PeakToTrough_data = [-3.9833
   -2.3939
  -29.4290
    1.3559
    7.2933];

input                       = struct;
input.dataFormat            = {'%.3f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lrr';
input.tableRowLabels        = rowLabels;
input.tableColLabels        = columnLabels;
input.data                  = [PeakToTrough_data PeakToTrough_model];
input.tableLabel            = 'table_role_of_crisis_risk';
output                      = latexTable(input);


%% Table 3: The importance of bank run risk for macroeconomic dynamics

rowLabels = {
    'StDev, Output (\%)', ...
    'StDev, Consumption (\%)', ...
    'StDev, Investment (\%)', ...
    'StDev, Bank Credit Spread (\% p.a.)', ...
    'StDev, Firm Credit Spread (\% p.a.)'};

columnLabels = modelname';

MeanVal         = table2array(Comparative_Statics.MeanVal);
SteadyVal       = Stats.Moments.SteadyVal;
StochSteadyVal  = table2array(Comparative_Statics.StochSteadyVal);
StDev           = table2array(Comparative_Statics.StDev);
CorrWithGDP     = table2array(Comparative_Statics.CorrWithGDP);

varVals = [100*StDev(1,:);
    100*StDev(2,:);
    100*StDev(3,:);
    400*StDev(18,:);
    400*StDev(19,:)];

input                       = struct;
input.dataFormat            = {'%.3f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lrrr';
input.data                  = varVals;
input.tableRowLabels        = rowLabels;
input.tableColLabels        = columnLabels;
input.tableLabel            = 'table_role_of_crisis_risk';
output                      = latexTable(input);

%% Table 4 Robustness checks

rowLabels = {
    'Mean, Panic Probability (\% p.a.)', ...
    'Corr. with Output, Panic Probability (\% p.a.)', ...
    'Mean, $StDev_t (Y_{t+1})$ (\%)', ...
    'Corr. with Output, $StDev_t (Y_{t+1})$ (\%)', ...
    'Mean, $VIX_t$ (\%)', ...
    'Corr. with Output, $VIX_t$ (\%)', ...
    'Mean, Bank Equity (\%)', ...        
    'Liquidation Discount (\%)',...
    'St. Dev., Output (\%)', ...
    'St. Dev., Consumption (\%)', ...
    'St. Dev., Investment (\%)', ...
    'Mean, Bank Credit Spread (\% p.a.)', ...
    'Mean, Firm Credit Spread (\% p.a.)', ...
    'St. Dev., Bank Credit Spread (\% p.a.)', ...
    'St. Dev., Firm Credit Spread (\% p.a.)'};

columnLabels = modelname';

nModels = length(columnLabels);

MeanVal         = table2array(Comparative_Statics.MeanVal);
SteadyVal       = Stats.Moments.SteadyVal;
StochSteadyVal  = table2array(Comparative_Statics.StochSteadyVal);
StDev           = table2array(Comparative_Statics.StDev);
CorrWithGDP     = table2array(Comparative_Statics.CorrWithGDP);

varVals = [400*MeanVal(25,:);
    CorrWithGDP(25,:);
    100*MeanVal(32,:);
    CorrWithGDP(32,:);
    MeanVal(39,:);
    CorrWithGDP(39,:);
    MeanVal(11,:);
    MeanVal(35,:);
    100*StDev(1,:);
    100*StDev(2,:);
    100*StDev(3,:);
    100*MeanVal(18,:);
    100*MeanVal(19,:);
    100*StDev(18,:);
    100*StDev(19,:);
    ];

input                       = struct;
input.dataFormat            = {'%.3f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lrrr';
input.data                  = varVals;
input.tableRowLabels        = rowLabels;
input.tableColLabels        = columnLabels;
input.tableLabel            = 'table_role_of_crisis_risk';
output                      = latexTable(input);

%% Table 7

rowLabels = {
    'Mean, Bank Credit Spread (\% p.a.)', ...
    'Mean, Firm Credit Spread (\% p.a.)', ...
    'Mean, Bank Equity (\%)', ...
    'Mean, Output', ...
    'Mean, Consumption', ...
    'Mean, Investment'};

columnLabels = modelname';

varVals = [
    400*StochSteadyVal(18,:);
    400*StochSteadyVal(19,:);
    100*StochSteadyVal(6,:)./StochSteadyVal(8,:);
    StochSteadyVal(1,:);
    StochSteadyVal(2,:);
    StochSteadyVal(3,:);
    ];

input                       = struct;
input.dataFormat            = {'%.3f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lrrr';
input.data                  = varVals;
input.tableRowLabels        = rowLabels;
input.tableColLabels        = columnLabels;
input.tableLabel            = 'table_role_of_preferences';
output                      = latexTable(input);

%% Table 6 & 8

rowLabels = {
    'Welfare, Mean (Baseline = 100)', ...
    'Output, Mean (Baseline = 100)', ...
    'Consumption, Mean (Baseline = 100)', ...
    'Output, St. Dev. (\%)', ...
    'Consumption, St. Dev. (\%)', ...
    'Mean, Panic Probability (\% p.a.)', ...
    'Mean, $StDev_t(Y_{t+1})$ (\%)', ...
    'Mean, $VIX_t$ (\%)', ...
    };

columnLabels = modelname';

nColumns = size(MeanVal,2);
denomIdx = 1:2:nColumns-1;

normVals = kron([MeanVal(27,denomIdx);
    MeanVal(1,denomIdx);
    MeanVal(2,denomIdx)],ones(1,2));

varVals = [100*MeanVal(27,:)./normVals(1,:);
    100*MeanVal(1,:)./normVals(2,:);
    100*MeanVal(2,:)./normVals(3,:);
    100*StDev(1,:)
    100*StDev(2,:)  
    400*MeanVal(25,:);
    100*MeanVal(32,:);
    MeanVal(39,:);

];

input                       = struct;
input.dataFormat            = {'%.3f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lrrr';
input.data                  = varVals;
input.tableRowLabels        = rowLabels;
input.tableColLabels        = columnLabels;
input.tableLabel            = 'table_role_of_preferences';
output                      = latexTable(input);

%% Store Results

save('ComparativeStatics.mat','Comparative_Statics')

% writetable(CS.StochSteadyVal,'Table_StochSteadyVal.txt','Delimiter','\t','WriteRowNames',true)
% writetable(CS.MeanVal,'Table_MeanVal.txt','Delimiter','\t','WriteRowNames',true)  
% writetable(CS.StDev,'Table_StDev.txt','Delimiter','\t','WriteRowNames',true)  
% writetable(CS.CorrWithGDP,'Table_CorrWithGDP.txt','Delimiter','\t','WriteRowNames',true)  
% writetable(CS.Mean_2StDev,'Table_Mean_2StDev.txt','Delimiter','\t','WriteRowNames',true)  
% writetable(CS.Pr_2StDev,'Table_Pr_2StDev.txt','Delimiter','\t','WriteRowNames',true)  
