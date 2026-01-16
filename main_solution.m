clear
close all

addpath('./auxiliary_functions')
addpath('./solve_model')
addpath('./simulate_model')
addpath('./analyze_model')
addpath('./auxiliary_functions/Smolyak_Anisotropic_JMMV_2014')
addpath('./auxiliary_functions/CompEcon Toolbox/CEtools')
addpath('./auxiliary_functions/eliduenisch-latexTable-5212622')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Options
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

opt = struct;

% General
opt.solveModel          = 1; % whether the model is solved or not
opt.simulModel          = 1; % whether the model is simulated or not
opt.createTables        = 1; % whether tables are created or not
opt.createIRFs          = 1; % whether IRFs are plotted or not
opt.plotPolicyFunctions = 1; % whether policy functions are plotted or not

% Solution details
opt.newGuess            = 0; % whether a new guess is used or not
opt.tol                 = [1e-5 1e-5]; % convergence criteria for the policy functions and net worth law of motion
opt.maxIter             = 500; % maximal number of iterations
opt.approxLevel         = [5 5]; % highest degree of Smolyak polynomials used to approximate the policy functions in the net worth and productivity dimensions
opt.weight_N            = 0.5; % attenuation weight for net worth
opt.weight_V            = 1; % attenuation weight for policy functions
opt.useOldSolution      = 1; % whether an old solution is loaded as initial guess or not

% Simulation details
opt.computeIRF          = 1; % whether IRFs are computed or not
opt.nEconomies          = 1e2; % number of economies that are simulated
opt.GIRF                = 0; % whether impulse response functions or generalized impulse response functions are computed
opt.seed = 1; % seed for MATLAB's random number generator

% model versions
opt.pref        = {'log'}; % preference specification. Options are log, CRRA (constant relative risk aversion), and EZ (Epstein-Zin)
opt.run         = {'with_runs'}; % banking panic type specification. Options are with_runs, no_runs, and unanticipated_runs.
opt.reg         = {'no_cr'}; % regulation. this is legacy in this code.

nPref = length(opt.pref);
nRun = length(opt.run);
nReg = length(opt.reg);

% We run the model over all combinations of preferences, bank runs and regulations
[ndPref,ndRun,ndReg] = ndgrid(1:nPref,1:nRun,1:nReg);

iPref   = vec(ndPref);
iRun    = vec(ndRun);
iReg    = vec(ndReg);

nModel = nPref*nRun*nReg;

model_solved = zeros(nModel,1);

for xx = 1:nModel
        
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Parameters
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
    p = setParams(opt.pref{iPref(xx)}, ...
        opt.run{iRun(xx)}, ...
        opt.reg{iReg(xx)});

    pathname = strcat('./Results/', ...
        opt.pref{iPref(xx)},'_', ...
        opt.run{iRun(xx)},'_', ...
        opt.reg{iReg(xx)});

    filename_solution = strcat(pathname,'/Results.mat');

    filename_simulation = strcat(pathname,'/Moments.mat');

    filename_guess = strcat('initialGuess_',opt.pref{iPref(xx)},'.mat');

    if opt.solveModel == 1
        
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %% Model Solution
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

            if opt.newGuess == 1
                delete(filename_guess)
            end

            if opt.useOldSolution == 1 && exist(filename_solution,'file') == 2
                load(filename_solution, ...
                    'pols','vals','funs','pols_run','vals_run','funs_run','grd')
                
                grd_old = grd;
                vals_run.Y = zeros(size(pols_run.C_H));
                
                save(filename_guess, ...
                    'pols','pols_run','vals','vals_run','funs','funs_run','grd_old')
            end

            if exist(pathname,'dir') == 0
                mkdir(pathname)
            end

            [pols,pols_run,vals,vals_run,funs,funs_run, ...
                grd,steady,steady_stoch,states_no_run,states_run] = ...
                solveModel(p,opt,filename_guess);

            save(filename_solution, ...
                'pols','vals','funs','pols_run','vals_run','funs_run','p','steady','steady_stoch','grd')
            
            grd_old = grd;

            save(filename_guess,'pols','pols_run','vals','vals_run','funs','funs_run','grd_old')
            
            model_solved(xx) = true;

    end
    
    if opt.simulModel == 1
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% Model Simulation
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        load(filename_solution)

        [Stats,TS,TSint] = simulateModel(pols,vals,funs,pols_run,vals_run,funs_run,p,steady,steady_stoch,opt,grd);
                
        save(filename_simulation,'Stats')
        
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Tables
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if opt.createTables == 1
        
        load(filename_simulation,'Stats')

        [Tables,Tables2] = createTables(p,Stats);
        
        data = table2array(Tables2);

        input                       = struct;
        input.dataFormat            = {'%.3f'};
        input.booktabs              = 1;
        input.tablePlacement        = 'ht';
        input.tableColumnAlignment  = 'lrrr';
        input.data                  = data;
        input.tableRowLabels        = Tables2.Properties.RowNames;
        input.tableColLabels        = {'Data','Model'};
        input.tableLabel            = 'table_model_fit';
        output                      = latexTable(input);
        fid=fopen('Tables/table_model_fit.tex','w');
        [nrows,~] = size(output);
        for row = 1:nrows
        fprintf(fid,'%s\n',output{row,:});
        end
        fclose(fid);

        input                       = struct;
        input.dataFormat            = {'%.2f'};
        input.booktabs              = 1;
        input.tablePlacement        = 'ht';
        input.tableColumnAlignment  = 'lrrrrr';
        input.data                  = table2array(Stats.Moments);
        input.tableRowLabels        = Stats.Moments.Properties.RowNames;
        input.tableColLabels        = Stats.Moments.Properties.VariableNames;
        input.tableLabel            = 'table_moments';
        output                      = latexTable(input);
        fid=fopen('Tables/table_moments.tex','w');
        [nrows,~] = size(output);
        for row = 1:nrows
        fprintf(fid,'%s\n',output{row,:});
        end
        fclose(fid);

        %% Table: deterministic vs stochastic steady state
        
        TSint_star = interpolate_on_rect_grid(funs_run,pols_run,grd);
        
        epsVal = 1e-3;
        
        SSS = Stats.Moments.StochSteadyVal;
        
        tableVals1 = [steady.Q steady.R_D steady.R_K steady.K_H steady.K_S steady.K steady.D steady.N_S steady.C_H steady.phi_S nan nan];
        tableVals2 = [SSS(9) SSS(11) SSS(12) SSS(2) SSS(3) SSS(2)+SSS(3) SSS(7) SSS(4) SSS(1) SSS(8) TSint_star.Q(log(p.mu_Z)) (TSint_star.Q(log(p.mu_Z) + epsVal) - TSint_star.Q(log(p.mu_Z) - epsVal))/(2*epsVal)];
    
        tableNames = {'$Q$','$R^D$','$R^K$','$K^H$','$K^B$','$K$','$D$','$N^B$','$C^H$','$\phi$','$Q*(Z_{SS})$','$dQ*/dZ(Z_{SS})$'};
    
        tt = table(tableVals1',tableVals2','RowNames',tableNames','VariableNames',{'Deterministic SS','Stochastic SS'});
    
        input                       = struct;
        input.dataFormat            = {'%.3f'};
        input.booktabs              = 1;
        input.tablePlacement        = 'ht';
        input.tableColumnAlignment  = 'lrr';
        input.data                  = tt;
        input.tableRowLabels        = tt.Properties.RowNames;
        input.tableColLabels        = tt.Properties.VariableNames;
        input.tableCaption          = 'Steady State Comparison';
        input.tableLabel            = 'table_deterministic_steady_state';
        output                      = latexTable(input);
        fid=fopen('./Tables/table_deterministic_steady_state.tex','w');
        [nrows,~] = size(output);
        for row = 1:nrows
        fprintf(fid,'%s\n',output{row,:});
        end
        fclose(fid);

    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Figures - need to update
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if opt.createIRFs == 1
        
        hf1 = createIRFGraphs( Stats );
        
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Policy Functions
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if opt.plotPolicyFunctions == 1
    
        load(filename_solution)
        
        TSint = interpolate_on_rect_grid(funs,pols,grd);

        plotPolicyFunctions(funs,pathname,TSint,steady,p);
        
    end

end
