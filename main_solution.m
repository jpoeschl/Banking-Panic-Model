clear
close

addpath('./auxiliary_functions')
addpath('./solve_model')
addpath('./simulate_model')
addpath('./auxiliary_functions/Smolyak_Anisotropic_JMMV_2014')
addpath('./auxiliary_functions/CompEcon Toolbox/CEtools')
addpath('./auxiliary_functions/altmany-export_fig-5b3965b')
addpath('./auxiliary_functions/eliduenisch-latexTable-5212622')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Options
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

opt = struct;

% General
opt.solveModel      = 1;
opt.simulModel      = 1;
opt.createTables    = 0;
opt.createFigures   = 1;
opt.createIRFs      = 1;
opt.plotPolicyFunctions = 0;
opt.computeEulerErrors = 0;

% Solution details
opt.newGuess    = 0;
opt.tol         = [1e-5 1e-5]; %  = [1e-3 1e-3];
opt.maxIter     = 500;
opt.approxLevel = [5 5];
opt.weight_N    = 0.5;
opt.weight_V    = 1;
opt.useOldSolution = 1;

% Simulation details
opt.no_run_counterfactual       = 0;
opt.event_study_alt_pref        = 0;
opt.event_study_policy          = 0;
opt.sunspot_shock               = 0;
opt.computeIRF                  = 1;
opt.nEconomies                  = 1e2;
opt.GIRF                        = 0;
opt.seed = 1;

opt.pref        = {'log'};
opt.run         = {'with_runs'};
opt.reg         = {'no_cr'};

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
        
%         try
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
%         catch
%             model_solved(xx) = false;
%         end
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

        blubb = plotPolicyFunctions(funs,pathname,TSint,steady,p);
        
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Table: deterministic vs stochastic steady state
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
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
    fid=fopen('Tables/table_deterministic_steady_state.tex','w');
    [nrows,~] = size(output);
    for row = 1:nrows
    fprintf(fid,'%s\n',output{row,:});
    end
    fclose(fid);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Compute Euler Errors - need to update
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if opt.computeEulerErrors == 1
        % vectorize the states from the simulation
        states = [vec(TS.N_S(TS.run_state == 0)) vec(TS.log_Z(TS.run_state == 0)) ];

        % select N states
        N = 1e5;
        states = states(end-N+1:end,:);

        % append the shocks to the states
        states_exo = [repmat(states,grd.n_Z,1) kron(grd.eps_Z,ones(N,1))];

        % compute future endogenous states
        N_S_prime   = TSint.N_S_prime_n2n(states_exo);

        S_H_prime   = TSint.K_H_prime(states);
        S_S_prime   = TSint.K_S_prime(states);
        
        % future bank run probability
        x_prime      = reshape(TSint.x_prime(states_exo),N,grd.n_Z);
%         x_prime_star = reshape(TSint.x_prime_star(states_exo),N,grd.n_Z);
%         p_prime = reshape(p.pi_start*(x_prime_star <= 1),N,grd.n_Z);
        x_prime_star = 0;
        p_prime = 0;

        % compute future exogenous states
        logZ_prime = (1-p.rho_Z)*log(p.mu_Z) + p.rho_Z*states_exo(:,2) + p.sigma_Z*states_exo(:,3);

        % future state vector
        states_next = [N_S_prime logZ_prime];
        states_next_run = [logZ_prime];

        % future consumption 
        C_H_prime = reshape(TSint.C_H(states_next),N,grd.n_Z);
%         C_H_prime_star = reshape(TSint.C_H_star(states_next_run),N,grd.n_Z);
        C_H_prime_star = 1;

        % future marginal utility
        MU_prime = p.beta*(C_H_prime).^(-p.sigma);
%         MU_prime_star = p.beta*(C_H_prime_star).^(-p.sigma).*(V_H_prime_star./Exp_V_H_prime).^(p.sigma - p.gamma);
        MU_prime_star = 1;


        % risk free interest rate
        R_D_prime = TSint.R_D_prime(states);

        % return on capital
        Q_prime         = TSint.Q(states_next);
%         Q_prime_star    = TSint.Q_star(states_next_run);

        Q               = TSint.Q(states);
        f_H             = max(p.eta_H*(S_H_prime - p.zeta_H),0);

        R_K_prime = reshape((exp(logZ_prime) + Q_prime),N,grd.n_Z);
%         R_K_prime_star = reshape((exp(logZ_prime) + Q_prime_star),N,grd.n_Z);
        R_K_prime_star = 1;
        
        % implied consumption (C.1)
        C_implied_C1 = (((MU_prime.*R_K_prime.*(1-p_prime) + ...
            MU_prime_star.*R_K_prime_star.*p_prime)*grd.Z_prob)./(Q + f_H)).^(-1/p.sigma);

        % implied consumption (C.2)
        C_implied_C2 = (R_D_prime.*(MU_prime.*min(x_prime,1).*(1-p_prime) + MU_prime_star.*min(x_prime_star,1).*p_prime)*grd.Z_prob).^(-1/p.sigma);

        % actual consumption
        C_act = TSint.C_H(states);

        Euler_error_C1 = log10(abs(C_implied_C1 - C_act));
        Euler_error_C2 = log10(abs(C_implied_C2 - C_act));

        mean_error_1 = mean(Euler_error_C1);
        mean_error_2 = mean(Euler_error_C2);

        hf = figure;

        subplot(1,2,1)
        histogram(Euler_error_C1)
        title('Error in the Capital FOC')
        ylabel('Density')
        xlabel('log10')
        yLim = ylim;
        hl = line([mean_error_1 mean_error_1],yLim);
        hl.Color = 'r';
        hl.LineWidth = 2;

        subplot(1,2,2)
        histogram(Euler_error_C2)
        title('Error in the Deposit FOC')
        ylabel('Density')
        xlabel('log10')
        yLim = ylim;
        hl = line([mean_error_2 mean_error_2],yLim);
        hl.Color = 'r';
        hl.LineWidth = 2;

        set(hf,'Color','white')
        hf.Units           = 'centimeters';
        hf.InnerPosition   = [1 1 21.59+1 0.33*(27.94+1)];
        export_fig('./Results/Euler_Errors','-pdf')

    end


end
