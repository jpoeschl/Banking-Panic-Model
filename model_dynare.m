%
% Status : main Dynare file
%
% Warning : this file is generated automatically by Dynare
%           from model file (.mod)

if isoctave || matlab_ver_less_than('8.6')
    clear all
else
    clearvars -global
    clear_persistent_variables(fileparts(which('dynare')), false)
end
tic0 = tic;
% Save empty dates and dseries objects in memory.
dates('initialize');
dseries('initialize');
% Define global variables.
global M_ options_ oo_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info ys0_ ex0_
options_ = [];
M_.fname = 'model_dynare';
M_.dynare_version = '4.5.0';
oo_.dynare_version = '4.5.0';
options_.dynare_version = '4.5.0';
%
% Some global variables initialization
%
global_initialization;
diary off;
diary('model_dynare.log');
M_.exo_names = 'a0';
M_.exo_names_tex = '{a0}';
M_.exo_names_long = 'Productivity Shock';
M_.exo_names = char(M_.exo_names, 'z0');
M_.exo_names_tex = char(M_.exo_names_tex, '{z0}');
M_.exo_names_long = char(M_.exo_names_long, 'Capital Quality Shock');
M_.endo_names = 'C';
M_.endo_names_tex = '{C}';
M_.endo_names_long = 'Consumption';
M_.endo_names = char(M_.endo_names, 'D');
M_.endo_names_tex = char(M_.endo_names_tex, '{D}');
M_.endo_names_long = char(M_.endo_names_long, 'Deposits');
M_.endo_names = char(M_.endo_names, 'phi_bank');
M_.endo_names_tex = char(M_.endo_names_tex, '{\phi_bank}');
M_.endo_names_long = char(M_.endo_names_long, 'Bank leverage');
M_.endo_names = char(M_.endo_names, 'Omega_bank');
M_.endo_names_tex = char(M_.endo_names_tex, '{\phi_bank}');
M_.endo_names_long = char(M_.endo_names_long, 'Bank value function');
M_.endo_names = char(M_.endo_names, 'N');
M_.endo_names_tex = char(M_.endo_names_tex, '{N}');
M_.endo_names_long = char(M_.endo_names_long, 'Incumbent bank net worth');
M_.endo_names = char(M_.endo_names, 'N_bar');
M_.endo_names_tex = char(M_.endo_names_tex, '{N_bar}');
M_.endo_names_long = char(M_.endo_names_long, 'Bank net worth');
M_.endo_names = char(M_.endo_names, 'Q');
M_.endo_names_tex = char(M_.endo_names_tex, '{Q}');
M_.endo_names_long = char(M_.endo_names_long, 'Asset price');
M_.endo_names = char(M_.endo_names, 'r_D_prime');
M_.endo_names_tex = char(M_.endo_names_tex, '{r_D_prime}');
M_.endo_names_long = char(M_.endo_names_long, 'Deposit rate');
M_.endo_names = char(M_.endo_names, 'r_K');
M_.endo_names_tex = char(M_.endo_names_tex, '{r_K}');
M_.endo_names_long = char(M_.endo_names_long, 'Rental rate of capital');
M_.endo_names = char(M_.endo_names, 'S_H');
M_.endo_names_tex = char(M_.endo_names_tex, '{S_H}');
M_.endo_names_long = char(M_.endo_names_long, 'End of period capital, households');
M_.endo_names = char(M_.endo_names, 'S_B');
M_.endo_names_tex = char(M_.endo_names_tex, '{S_B}');
M_.endo_names_long = char(M_.endo_names_long, 'End of period capital, banks');
M_.endo_names = char(M_.endo_names, 'Y');
M_.endo_names_tex = char(M_.endo_names_tex, '{Y}');
M_.endo_names_long = char(M_.endo_names_long, 'Output');
M_.endo_names = char(M_.endo_names, 'lambda_bc');
M_.endo_names_tex = char(M_.endo_names_tex, '{lamdba_bc}');
M_.endo_names_long = char(M_.endo_names_long, 'HH Budget Constraint Multiplier');
M_.endo_names = char(M_.endo_names, 'spread');
M_.endo_names_tex = char(M_.endo_names_tex, '{spread}');
M_.endo_names_long = char(M_.endo_names_long, 'Credit spread');
M_.endo_names = char(M_.endo_names, 'A');
M_.endo_names_tex = char(M_.endo_names_tex, '{A}');
M_.endo_names_long = char(M_.endo_names_long, 'Productivity');
M_.endo_names = char(M_.endo_names, 'Z');
M_.endo_names_tex = char(M_.endo_names_tex, '{Z}');
M_.endo_names_long = char(M_.endo_names_long, 'Capital Quality');
M_.endo_names = char(M_.endo_names, 'E_R_K');
M_.endo_names_tex = char(M_.endo_names_tex, '{E_R_L}');
M_.endo_names_long = char(M_.endo_names_long, 'Expected Return on Capital');
M_.endo_names = char(M_.endo_names, 'R_D_prime');
M_.endo_names_tex = char(M_.endo_names_tex, '{R_D_prime}');
M_.endo_names_long = char(M_.endo_names_long, 'Return on Deposits');
M_.endo_partitions = struct();
M_.param_names = 'p_alpha';
M_.param_names_tex = '{\alpha}';
M_.param_names_long = 'Returns to Scale';
M_.param_names = char(M_.param_names, 'p_beta');
M_.param_names_tex = char(M_.param_names_tex, 'p\_beta');
M_.param_names_long = char(M_.param_names_long, 'p_beta');
M_.param_names = char(M_.param_names, 'p_gamma');
M_.param_names_tex = char(M_.param_names_tex, 'p\_gamma');
M_.param_names_long = char(M_.param_names_long, 'p_gamma');
M_.param_names = char(M_.param_names, 'p_delta');
M_.param_names_tex = char(M_.param_names_tex, '{\delta}');
M_.param_names_long = char(M_.param_names_long, 'Depreciation Rate');
M_.param_names = char(M_.param_names, 'p_zeta');
M_.param_names_tex = char(M_.param_names_tex, 'p\_zeta');
M_.param_names_long = char(M_.param_names_long, 'p_zeta');
M_.param_names = char(M_.param_names, 'p_eta');
M_.param_names_tex = char(M_.param_names_tex, 'p\_eta');
M_.param_names_long = char(M_.param_names_long, 'p_eta');
M_.param_names = char(M_.param_names, 'p_theta');
M_.param_names_tex = char(M_.param_names_tex, 'p\_theta');
M_.param_names_long = char(M_.param_names_long, 'p_theta');
M_.param_names = char(M_.param_names, 'p_mu_A');
M_.param_names_tex = char(M_.param_names_tex, 'p\_mu\_A');
M_.param_names_long = char(M_.param_names_long, 'p_mu_A');
M_.param_names = char(M_.param_names, 'p_mu_Z');
M_.param_names_tex = char(M_.param_names_tex, 'p\_mu\_Z');
M_.param_names_long = char(M_.param_names_long, 'p_mu_Z');
M_.param_names = char(M_.param_names, 'p_psi');
M_.param_names_tex = char(M_.param_names_tex, 'p\_psi');
M_.param_names_long = char(M_.param_names_long, 'p_psi');
M_.param_names = char(M_.param_names, 'p_rho_A');
M_.param_names_tex = char(M_.param_names_tex, 'p\_rho\_A');
M_.param_names_long = char(M_.param_names_long, 'p_rho_A');
M_.param_names = char(M_.param_names, 'p_rho_Z');
M_.param_names_tex = char(M_.param_names_tex, 'p\_rho\_Z');
M_.param_names_long = char(M_.param_names_long, 'p_rho_Z');
M_.param_names = char(M_.param_names, 'p_sigma_A');
M_.param_names_tex = char(M_.param_names_tex, 'p\_sigma\_A');
M_.param_names_long = char(M_.param_names_long, 'p_sigma_A');
M_.param_names = char(M_.param_names, 'p_sigma_Z');
M_.param_names_tex = char(M_.param_names_tex, 'p\_sigma\_Z');
M_.param_names_long = char(M_.param_names_long, 'p_sigma_Z');
M_.param_names = char(M_.param_names, 'p_sigma');
M_.param_names_tex = char(M_.param_names_tex, 'p\_sigma');
M_.param_names_long = char(M_.param_names_long, 'p_sigma');
M_.param_names = char(M_.param_names, 'p_chi');
M_.param_names_tex = char(M_.param_names_tex, 'p\_chi');
M_.param_names_long = char(M_.param_names_long, 'p_chi');
M_.param_names = char(M_.param_names, 'p_W_B');
M_.param_names_tex = char(M_.param_names_tex, 'p\_W\_B');
M_.param_names_long = char(M_.param_names_long, 'p_W_B');
M_.param_names = char(M_.param_names, 'p_W_H');
M_.param_names_tex = char(M_.param_names_tex, 'p\_W\_H');
M_.param_names_long = char(M_.param_names_long, 'p_W_H');
M_.param_partitions = struct();
M_.exo_det_nbr = 0;
M_.exo_nbr = 2;
M_.endo_nbr = 18;
M_.param_nbr = 18;
M_.orig_endo_nbr = 18;
M_.aux_vars = [];
M_.Sigma_e = zeros(2, 2);
M_.Correlation_matrix = eye(2, 2);
M_.H = 0;
M_.Correlation_matrix_ME = 1;
M_.sigma_e_is_diagonal = 1;
M_.det_shocks = [];
options_.block=0;
options_.bytecode=0;
options_.use_dll=0;
M_.hessian_eq_zero = 1;
erase_compiled_function('model_dynare_static');
erase_compiled_function('model_dynare_dynamic');
M_.orig_eq_nbr = 18;
M_.eq_nbr = 18;
M_.ramsey_eq_nbr = 0;
M_.lead_lag_incidence = [
 0 6 0;
 1 7 0;
 0 8 0;
 0 9 24;
 0 10 25;
 0 11 0;
 0 12 26;
 2 13 0;
 0 14 27;
 0 15 0;
 3 16 0;
 0 17 0;
 0 18 28;
 0 19 0;
 4 20 0;
 5 21 0;
 0 22 0;
 0 23 0;]';
M_.nstatic = 8;
M_.nfwrd   = 5;
M_.npred   = 5;
M_.nboth   = 0;
M_.nsfwrd   = 5;
M_.nspred   = 5;
M_.ndynamic   = 10;
M_.equations_tags = {
  1 , 'name' , 'Stationary productivity shock' ;
  2 , 'name' , 'Stationary capital quality shock' ;
  3 , 'name' , 'Households: budget constraint multiplier' ;
  4 , 'name' , 'Households: deposit FOC (r_D_prime)' ;
  5 , 'dynamic' , '' ;
  5 , 'name' , 'Households: capital FOC (S_H)' ;
  6 , 'name' , 'Capital: Market clearing' ;
  7 , 'name' , 'Banks: leverage condition' ;
  8 , 'name' , 'Banks: value function' ;
  9 , 'name' , 'Banks: Incumbent net worth LOM' ;
  10 , 'name' , 'Banks: All bank net worth LOM' ;
  11 , 'name' , 'Banks: Definition of deposits' ;
  12 , 'name' , 'Firm capital FOC' ;
  13 , 'name' , 'Definition of Leverage' ;
  14 , 'name' , 'Definition of Output' ;
  15 , 'name' , 'Aggregate resource constraint (C)' ;
  16 , 'name' , 'Definition of the Spread' ;
  17 , 'name' , 'Definition of the Expected Return on Capital' ;
  18 , 'name' , 'Definition of the Gross Deposit Rate' ;
};
M_.static_and_dynamic_models_differ = 1;
M_.exo_names_orig_ord = [1:2];
M_.maximum_lag = 1;
M_.maximum_lead = 1;
M_.maximum_endo_lag = 1;
M_.maximum_endo_lead = 1;
oo_.steady_state = zeros(18, 1);
M_.maximum_exo_lag = 0;
M_.maximum_exo_lead = 0;
oo_.exo_steady_state = zeros(2, 1);
M_.params = NaN(18, 1);
M_.NNZDerivatives = [59; -1; -1];
M_.params( 8 ) = (-4.374058465024705);
p_mu_A = M_.params( 8 );
M_.params( 11 ) = 0.95;
p_rho_A = M_.params( 11 );
M_.params( 13 ) = 0.01;
p_sigma_A = M_.params( 13 );
M_.params( 2 ) = 0.99;
p_beta = M_.params( 2 );
M_.params( 3 ) = 1;
p_gamma = M_.params( 3 );
M_.params( 15 ) = 1;
p_sigma = M_.params( 15 );
M_.params( 16 ) = 0.01;
p_chi = M_.params( 16 );
M_.params( 5 ) = 0.065;
p_zeta = M_.params( 5 );
M_.params( 18 ) = 0.045;
p_W_H = M_.params( 18 );
M_.params( 6 ) = 0.05;
p_eta = M_.params( 6 );
M_.params( 10 ) = 0.19;
p_psi = M_.params( 10 );
M_.params( 17 ) = 0.0011;
p_W_B = M_.params( 17 );
M_.params( 9 ) = 0;
p_mu_Z = M_.params( 9 );
M_.params( 12 ) = 0.95;
p_rho_Z = M_.params( 12 );
M_.params( 14 ) = 0.01;
p_sigma_Z = M_.params( 14 );
M_.params( 4 ) = 0;
p_delta = M_.params( 4 );
%
% SHOCKS instructions
%
M_.exo_det_length = 0;
M_.Sigma_e(1, 1) = 1;
M_.Sigma_e(2, 2) = 0;
%
% INITVAL instructions
%
options_.initval_file = 0;
oo_.steady_state( 12 ) = 0.0587;
oo_.steady_state( 1 ) = 0.0548;
oo_.steady_state( 2 ) = 0.6295;
oo_.steady_state( 3 ) = 10;
oo_.steady_state( 5 ) = 0.0675;
oo_.steady_state( 6 ) = oo_.steady_state(5);
oo_.steady_state( 7 ) = 1;
oo_.steady_state( 8 ) = 1/M_.params(2)-1;
oo_.steady_state( 18 ) = 1/M_.params(2);
oo_.steady_state( 17 ) = oo_.steady_state(9)+1-M_.params(4);
oo_.steady_state( 13 ) = oo_.steady_state(1)^(-M_.params(15));
oo_.steady_state( 14 ) = oo_.steady_state(9)+1-M_.params(4)-(1+oo_.steady_state(8));
oo_.steady_state( 15 ) = exp(M_.params(8));
oo_.steady_state( 9 ) = oo_.steady_state(15);
oo_.steady_state( 16 ) = 1;
oo_.steady_state( 4 ) = M_.params(10)*oo_.steady_state(3);
oo_.steady_state( 10 ) = 0.3052;
oo_.steady_state( 11 ) = 0.6948;
if M_.exo_nbr > 0
	oo_.exo_simul = ones(M_.maximum_lag,1)*oo_.exo_steady_state';
end
if M_.exo_det_nbr > 0
	oo_.exo_det_simul = ones(M_.maximum_lag,1)*oo_.exo_det_steady_state';
end
resid;
steady;
oo_.dr.eigval = check(M_,options_,oo_);
options_.loglinear = 1;
options_.order = 1;
var_list_ = char('A','C','S_B','phi_bank','Q','N_bar','R_D_prime','D','E_R_K');
info = stoch_simul(var_list_);
save('model_dynare_results.mat', 'oo_', 'M_', 'options_');
if exist('estim_params_', 'var') == 1
  save('model_dynare_results.mat', 'estim_params_', '-append');
end
if exist('bayestopt_', 'var') == 1
  save('model_dynare_results.mat', 'bayestopt_', '-append');
end
if exist('dataset_', 'var') == 1
  save('model_dynare_results.mat', 'dataset_', '-append');
end
if exist('estimation_info', 'var') == 1
  save('model_dynare_results.mat', 'estimation_info', '-append');
end
if exist('dataset_info', 'var') == 1
  save('model_dynare_results.mat', 'dataset_info', '-append');
end
if exist('oo_recursive_', 'var') == 1
  save('model_dynare_results.mat', 'oo_recursive_', '-append');
end


disp(['Total computing time : ' dynsec2hms(toc(tic0)) ]);
if ~isempty(lastwarn)
  disp('Note: warning(s) encountered in MATLAB/Octave code')
end
diary off
