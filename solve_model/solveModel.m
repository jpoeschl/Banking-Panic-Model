function [pols,pols_run,vals,vals_run,funs,funs_run, ...
    grd,steady,steady_stoch,states_no_run,states_run,out] = solveModel(p,opt,filename_guess)
        
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Steady State
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

K = 1;

handle = @(x) computeSteadyState(x,p);

x0 = [1 0.6 0.1]'*K;
x1 = fsolve(handle,x0);

[~,steady] = handle(x1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% export the deterministic steady state as table
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tableVals = [steady.Q steady.R_D steady.R_K steady.K_H steady.K_S steady.K steady.D steady.N_S steady.C_H steady.phi_S];

tableNames = {'$Q$','$R^D$','$R^K$','$K^H$','$K^B$','$K$','$D$','$N^B$','$C^H$','$\phi$'};

tt = table(tableVals','RowNames',tableNames','VariableNames',{'Steady State'});

input                       = struct;
input.dataFormat            = {'%.3f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lr';
input.data                  = tt;
input.tableRowLabels        = tt.Properties.RowNames;
input.tableColLabels        = tt.Properties.VariableNames;
input.tableCaption          = 'Deterministic steady state';
input.tableLabel            = 'table_deterministic_steady_state';
output                      = latexTable(input);
fid=fopen('Tables/table_deterministic_steady_state.tex','w');
[nrows,~] = size(output);
for row = 1:nrows
fprintf(fid,'%s\n',output{row,:});
end
fclose(fid);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Grid and State Space
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[grd,states_no_run,states_run,funs,funs_run] = setupGrid(p,steady,opt);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Initial Guess
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[pols,pols_run,vals,vals_run] = setInitialGuess(p,steady,grd,states_no_run,states_run,filename_guess);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Initial Stochastic SS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

steady_stoch        = struct;
steady_stoch.N_S    = steady.N_S;
steady_stoch.K      = steady.K;
steady_stoch.log_Z  = p.mu_Z;
% 
% steady_stoch = computeStochasticSteadyState( p,steady_stoch,funs,pols,grd );

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Interpolation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[funs,funs_run] = interpolFuns(funs,funs_run,vals,vals_run);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Solution Algorithm
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
vError1 = 10;
nError1 = 10;
iter = 1;

options = optimset('Display','off','MaxIter',5e3,'MaxFunEvals',5e3);

Z_prob_ext      = kron(grd.Xi_prob,grd.Z_prob);

while (vError1 > opt.tol(1) || nError1 > opt.tol(2)) && iter <= opt.maxIter
    tic

    pols_old        = pols;
    pols_run_old    = pols_run;

    vals_old        = vals;
    vals_run_old    = vals_run;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % find the no run policy functions
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [pols,vals] = computeNoRunSolution(p,steady,grd,states_no_run,funs,funs_run, ...
        pols_old,steady_stoch,options);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % find the run policy functions
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [pols_run,vals_run] = computeRunSolution(p,steady,grd,states_run,funs,funs_run, ...
        pols_run_old,steady_stoch,options);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % update the stochastic steady state
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
%     steady_stoch = computeStochasticSteadyState( p,steady_stoch,funs,pols,grd );
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Convergence Criterium and Output
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    valueDiff_norun = [vals.C_H; vals.V_S; vals.V_H] - ...
        [vals_old.C_H; vals_old.V_S; vals_old.V_H];
    valueDiff_run = [vals_run.C_H; vals_run.V_H] - ...
        [vals_run_old.C_H; vals_run_old.V_H];
    
    vError_norun = norm(valueDiff_norun,'inf');
    vError_run = norm(valueDiff_run,'inf');
    vError = max(vError_norun,vError_run);
    nError = norm((max(pols.N_S_prime_n2n,0) - ...
        max(pols_old.N_S_prime_n2n,0))*Z_prob_ext,'inf');
    
    [maxErr_n_column,maxPos_n_column] = max(abs(max(pols.N_S_prime_n2n,0) - max(pols_old.N_S_prime_n2n,0)));
    [maxErr_n,maxCol_n] = max(maxErr_n_column);
    maxRow_n = maxPos_n_column(maxCol_n);
    
    if iter > 2
        vError1 = vError;
        nError1 = nError;
    end
    
    elapsedTime = toc;
    
    if mod(iter,1) == 0  || iter == 1
        fprintf('Iteration %d: \n',iter);
        fprintf('Elapsed Time: %6.2f Seconds \n',elapsedTime);
        fprintf('Value Function Error, No Run: %6.6f \n',vError_norun)
        fprintf('Value Function Error, Run: %6.6f \n',vError_run)
        fprintf('Net Worth Error %6.6f \n \n',nError)
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Attenuation (Smoothing)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    weight_N = opt.weight_N;
    weight_V = opt.weight_V;

    pols.N_S_prime_n2n          = weight_N*pols.N_S_prime_n2n + (1-weight_N)*pols_old.N_S_prime_n2n; 
    pols.N_S_prime_n2r          = weight_N*pols.N_S_prime_n2r + (1-weight_N)*pols_old.N_S_prime_n2r;
    pols.p_prime                = weight_N*pols.p_prime + (1-weight_N)*pols_old.p_prime;
    pols.x_prime                = weight_N*pols.x_D_prime_star + (1-weight_N)*pols_old.x_D_prime_star;
    pols.Q                      = weight_N*pols.Q + (1-weight_N)*pols_old.Q;
    
    pols_run.Q                  = weight_N*pols_run.Q + (1-weight_N)*pols_run_old.Q;
    
    vals.C_H            = weight_V*vals.C_H + (1-weight_V)*vals_old.C_H;
    vals.V_S            = weight_V*vals.V_S + (1-weight_V)*vals_old.V_S;
    vals.Q              = weight_N*vals.Q + (1-weight_N)*vals_old.Q;
    
    vals_run.C_H       = weight_V*vals_run.C_H + (1-weight_V)*vals_run_old.C_H;
    vals_run.Q         = weight_N*vals_run.Q + (1-weight_N)*vals_run_old.Q;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Interpolation
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%s
    
    [funs,funs_run] = interpolFuns(funs,funs_run,vals,vals_run);
    
    iter = iter + 1;
end

out = struct;
out.vError = vError1;
out.nError = nError1;
out.iter   = iter;
