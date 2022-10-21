function hf1 = createIRFGraphs( Stats )


% nVars = length(Stats.eventStudy.Properties.RowNames);
nVars = 45;
time = -9:30;

var_set = [5 1 3 8 9 13 12 4 11 18 7];
nRows = 4;
nCols = 3;   

fileName = 'IRF_full_1';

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
    % IRF 1 - Global Model
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    plot(time,100*Stats.IRF.IRF_negative(ii,:)/100,'LineWidth',lineWidth,'DisplayName','Baseline')
    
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

hl = legend('Global Solution','Dynare');
hl.Location = 'SouthEast';
% hl.Orientation = 'horizontal';
% hl.Position = [0.377705572098908,0.034896863030736,0.247162669859498,0.02227171439105];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Export
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

export_fig(strcat(fileName),'-pdf')

%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run IRF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fileName = 'IRF_run_1';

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
    % IRF 1 - Global Model with Run
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    plot(time,100*Stats.IRF.IRF_run(ii,:)/100,'LineWidth',lineWidth,'DisplayName','Baseline')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % IRF 2 - Global Model without Run
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    plot(time,100*Stats.IRF.IRF_no_run(ii,:)/100,'--','LineWidth',lineWidth,'DisplayName','Baseline')
    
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

hl = legend('Run','No Run');
hl.Location = 'SouthEast';
% hl.Orientation = 'horizontal';
% hl.Position = [0.377705572098908,0.034896863030736,0.247162669859498,0.02227171439105];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Export
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

export_fig(strcat(fileName),'-pdf')