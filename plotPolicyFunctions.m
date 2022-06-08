function pols_N = plotPolicyFunctions(funs,pathname,int)

var_names = fieldnames(int);

nVars = length(var_names);

epsZ_val = 75;
epsXi_val = 1;

prodLow = 5;
prodMid = 10;
prodHig = 15;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Policies as function of bank net worth and productivity
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

n_N = size(int.K_H_prime.Values,1);

pols_N = zeros(n_N,nVars);

figure

for ii = 1:nVars
    
    current_var = var_names{ii};
    
    eval(strcat('var_vals = int.',current_var,'.Values;'))
    
    subplot(6,8,ii)
    
    if ndims(var_vals) == 4
        plot(squeeze(var_vals(:,10,10,prodLow)));
        hold
        plot(squeeze(var_vals(:,10,10,prodMid)));
        plot(squeeze(var_vals(:,10,10,prodHig)));
        xlabel('N^B')
        
        pols_N(:,ii) = squeeze(var_vals(:,10,10,prodMid));
    elseif ndims(var_vals) == 5
        
        var_vals = max(var_vals,0);
        
        plot(squeeze(var_vals(:,10,10,prodLow,epsZ_val,epsXi_val)));
        hold
        plot(squeeze(var_vals(:,10,10,prodMid,epsZ_val,epsXi_val)));
        plot(squeeze(var_vals(:,10,10,prodHig,epsZ_val,epsXi_val)));
        xlabel('N^B')
        
        pols_N(:,ii) = squeeze(var_vals(:,10,10,prodMid,epsZ_val,epsXi_val));
    end
    
    
    title(current_var,'Interpreter','none')
        
end

legend('Low Prod','Medium Prod','High Prod')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Leverage and Bank Lending as a Function of Net Worth
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

textOptions = {'Interpreter','Latex'};

xVals = linspace(funs.orig_min(1),funs.orig_max(1),n_N);

hf1 = figure;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot 1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
subplot(1,2,1)
plot(xVals,1./pols_N(:,19),'b','LineWidth',4)
hold
plot(xVals,1./pols_N(:,12),'k:','LineWidth',2)
plot(xVals,1./pols_N(:,20),'r--','LineWidth',2)
hl = legend('Binding CR','Regulatory CR','Market CR');
xlabel('Bank Net Worth ($N^B_t$)',textOptions{:})
ylabel('Capital Ratio ($1/\phi^B_t$)',textOptions{:})

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot 2
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
subplot(1,2,2)
plot(xVals,pols_N(:,19).*xVals','b','LineWidth',4)
hold
plot(xVals,pols_N(:,12).*xVals','k:','LineWidth',2)
plot(xVals,pols_N(:,20).*xVals','r--','LineWidth',2)
xlabel('Bank Net Worth ($N^B_t$)',textOptions{:})
ylabel('Bank Lending ($Q_t A^B_{t+1}$)',textOptions{:})

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Legend
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
set(hl,textOptions{:},'Location','NorthWest', ...
    'Orientation','Vertical')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Size and background
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
set(hf1,'Color','white')
hf1.Units           = 'centimeters';
hf1.InnerPosition   = [1 1 (21.59+1) (0.66*27.94+1)/2];

if strcmp(pathname,'./Results/EZ_with_runs_with_cr') == 1
    export_fig(strcat(pathname,'/Policy_Functions_with_cr'),'-pdf')
elseif strcmp(pathname,'./Results/EZ_with_runs_with_ccyb') == 1
    export_fig(strcat(pathname,'/Policy_Functions_with_ccyb'),'-pdf')
elseif strcmp(pathname,'./Results/EZ_with_runs_with_ccyb_alt') == 1
    export_fig(strcat(pathname,'/Policy_Functions_with_ccyb'),'-pdf')
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Multiplicity as a function of the states
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

K_val = 10;
I_val = 10;
Z_val = 10;

safe_zone = double(squeeze(int.x_prime.Values(:,K_val,I_val,Z_val,:,epsXi_val)) > 1 & ...
    squeeze(int.x_prime_star.Values(:,K_val,I_val,Z_val,:,epsXi_val)) > 1);

% safe_zone(safe_zone == 0) = nan;

multiplicity_zone = double(squeeze(int.x_prime.Values(:,K_val,I_val,Z_val,:,epsXi_val)) > 1 & ...
    squeeze(int.x_prime_star.Values(:,K_val,I_val,Z_val,:,epsXi_val)) <= 1);

% multiplicity_zone(multiplicity_zone == 0) = nan;

crisis_zone = double(squeeze(int.x_prime.Values(:,K_val,I_val,Z_val,:,epsXi_val)) <= 1 & ...
    squeeze(int.x_prime_star.Values(:,K_val,I_val,Z_val,:,epsXi_val)) <= 1);

% crisis_zone(crisis_zone == 0) = nan;

crisis_plot = 2*safe_zone + 1*multiplicity_zone + 0*crisis_zone;

figure
contourf(crisis_plot,[0 1 2])
ylabel('Bank net worth, t-1')
xlabel('Productivity, t')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Policies as function of productivity
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure

for ii = 1:nVars
    
    current_var = var_names{ii};
    
    eval(strcat('var_vals = int.',current_var,'.Values;'))
    
    subplot(8,6,ii)
    
    if ndims(var_vals) == 4
        plot(squeeze(var_vals(10,10,10,:)));
        xlabel('Z')
    elseif ndims(var_vals) == 3
        plot(squeeze(var_vals(10,10,:)));
        xlabel('Z')
    elseif ndims(var_vals) == 6
        plot(squeeze(var_vals(10,10,10,:,epsZ_val,epsXi_val)));
        xlabel('Z')
    end
    
    
    title(current_var,'Interpreter','none')
    
end

legend('Low Prod','Medium Prod','High Prod')