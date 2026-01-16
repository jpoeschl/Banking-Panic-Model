function [funs,funs_run] = interpolFuns(funs,funs_run,vals,vals_run)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Interpolation, No Run
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% interpolated values
funs.C_H = funs.base_poly\vals.C_H;
funs.V_H = funs.base_poly\vals.V_H; 
funs.V_S = funs.base_poly\vals.V_S;  
funs.Q   = funs.base_poly\vals.Q;    
funs.Y   = funs.base_poly\vals.Y;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Interpolation, Run
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

funs_run.C_H = funs_run.base_poly\vals_run.C_H;
funs_run.V_H = funs_run.base_poly\vals_run.V_H;
funs_run.V_S = zeros(size(funs_run.V_H));
funs_run.Q   = funs_run.base_poly\vals_run.Q;
funs_run.Y   = funs_run.base_poly\vals_run.Y; 