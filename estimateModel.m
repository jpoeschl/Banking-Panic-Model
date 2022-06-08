function minimization_criterion = estimateModel(paramVals,type)

outer_loop_tic = tic;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Options
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

opt = struct;

% general
opt.solveModel      = 1;
opt.simulModel      = 1;

% solution details
opt.newGuess    = 0;
opt.tol         = [1e-4 1e-4];
opt.maxIter     = 1e3;
opt.approxLevel = [4 4 4 4];
opt.weight_N    = 0.25;
opt.weight_V    = 1;
opt.useOldSolution = 0;

% simulation details
opt.no_run_counterfactual       = 0;
opt.event_study_alt_pref        = 0;
opt.event_study_policy          = 0;
opt.computeIRF                  = 0;
opt.seed = rng;

opt.pref        = {'EZ'};
opt.run         = {'with_runs'};
if strcmp(type,'estimation') == 1 
    opt.reg         = {'no_cr'};
elseif strcmp(type,'optimal_policy') == 1
    opt.reg         = {'with_ccyb'};
end

nPref = length(opt.pref);
nRun = length(opt.run);
nReg = length(opt.reg);

[ndPref,ndRun,ndReg] = ndgrid(1:nPref,1:nRun,1:nReg);

iPref   = vec(ndPref);
iRun    = vec(ndRun);
iReg    = vec(ndReg);

xx = 1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Paths
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

pathname = strcat('./Results/', ...
    opt.pref{iPref(xx)},'_', ...
    opt.run{iRun(xx)},'_', ...
    opt.reg{iReg(xx)});

filename_solution = strcat(pathname,'/Results.mat');

filename_simulation = strcat(pathname,'/Moments.mat');

filename_guess = strcat('initialGuess_',opt.pref{iPref(xx)},'.mat');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parameters - Baseline
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

p = setParams(opt.pref{iPref(xx)}, ...
    opt.run{iRun(xx)}, ...
    opt.reg{iReg(xx)});

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parameters - Adjusted
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if strcmp(type,'estimation') == 1
    p.rho_Z         = paramVals(1);               
    p.sigma_Z       = paramVals(2); 
    p.theta         = paramVals(3);              
    p.sigma         = paramVals(4);                      
    p.gamma         = paramVals(5); 
    p.psi_SSS       = paramVals(6);
    p.eta_H     	= paramVals(7);             
    p.zeta          = paramVals(8);
    p.sigma_S       = paramVals(9);                
    p.pi_start      = paramVals(10);
    p.pi_start_sim  = paramVals(10);
elseif strcmp(type,'optimal_policy') == 1
    p.tau           = paramVals(1);
    p.phi_bar       = paramVals(2);
    p.N_bar         = paramVals(3);
end

try
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Model Solution
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if opt.newGuess == 1
        delete(filename_guess)
    end

    if exist(pathname,'dir') == 0
        mkdir(pathname)
    end

    [pols,pols_run,vals,vals_run,funs,funs_run, ...
        grd,steady,steady_stoch,~,~,out] = solveModel(p,opt,filename_guess);

    save(filename_solution, ...
        'pols','vals','funs','pols_run','vals_run','funs_run','p','steady','steady_stoch','grd')
    
    grd_old = grd;

    save(filename_guess,'pols','pols_run','vals','vals_run','funs','funs_run','grd_old')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Model Simulation
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    Stats = simulateModel(pols,vals,funs,pols_run,vals_run,funs_run,p,steady,steady_stoch,opt,grd);

    save(filename_simulation,'Stats')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Output
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    Tables = createTables(p,Stats);
    
    if strcmp(type,'estimation') == 1
        minimization_criterion = Tables.pct_deviation(end);
    elseif strcmp(type,'optimal_policy') == 1
        minimization_criterion = - Stats.Moments.MeanVal(27);
    end
    
    if out.vError > opt.tol(1) || out.nError > opt.tol(2)
        disp('Model did not converge')
        
        minimization_criterion = inf;
    end
    
    save('current_params.mat','paramVals','Tables')

catch
    
    disp('Something went wrong')
    
    minimization_criterion = inf;
    
end

toc(outer_loop_tic)


