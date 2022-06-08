clear

opt.pref        = {'EZ'};
opt.run         = {'no_runs'};
opt.reg         = {'no_cr','with_ccyb_alt'};

%% Some technical stuff

nPref = length(opt.pref);
nRun = length(opt.run);
nReg = length(opt.reg);

[ndReg,ndRun,ndPref] = ndgrid(1:nReg,1:nRun,1:nPref);

iPref   = vec(ndPref);
iRun    = vec(ndRun);
iReg    = vec(ndReg);

nModel = nPref*nRun*nReg;

%% Load results, store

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

    filename_solution = strcat(pathname,'/Results.mat');
    
    load(filename_solution)
    
    welfare(:,xx) = vals.V_H;
    
end

%% interpolate on rectangular grid

sz_array = [25 20 20 20];

[nd_welfare_new,cellVals,states_poly] = smolyak_plot(welfare(:,2),funs,sz_array);
[nd_welfare_old] = smolyak_plot(welfare(:,1),funs,sz_array,states_poly);

nd_welfare_gain = 100*(log(nd_welfare_new) - log(nd_welfare_old));
% nd_welfare_gain = 100*(log(nd_welfare_new));

cell_grid       = {cellVals{1},cellVals{2},cellVals{3},cellVals{4}};

int = struct;
int.welfare_gain       = griddedInterpolant(cell_grid,nd_welfare_gain);

%% plot

subplot(1,3,1)
contourf(squeeze(int.welfare_gain.Values(:,5,10,:)),'ShowText','on')
title('Low Capital')
xlabel('Productivity')
ylabel('Net Worth')
zlabel('Welfare Gain')
subplot(1,3,2)
contourf(squeeze(int.welfare_gain.Values(:,10,10,:)),'ShowText','on')
title('Medium Capital')
xlabel('Productivity')
ylabel('Net Worth')
zlabel('Welfare Gain')
subplot(1,3,3)
contourf(squeeze(int.welfare_gain.Values(:,15,10,:)),'ShowText','on')
title('High Capital')
xlabel('Productivity')
ylabel('Net Worth')
zlabel('Welfare Gain')