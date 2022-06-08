function [ nextVals_run ] = computeExpectations_run( nextStates_run,funs_run )

n_Z = size(nextStates_run,1);

% adjust the evaluation point to lie within the grid
nextStates_int = nextStates_run;
for ii = 1:size(nextStates_run,2)
    nextStates_int(:,ii) = bound(nextStates_run(:,ii),funs_run.orig_min(ii),funs_run.orig_max(ii));
end

nextStates_unit =  Rescale(nextStates_int,funs_run.unit_min,funs_run.unit_max, ...
    funs_run.orig_min,funs_run.orig_max);
nextStates_poly = Smolyak_Polynomial(nextStates_unit,funs_run.nDims, ...
    funs_run.max_approx_level,funs_run.elem);

% evaluate the interpolated functions
C_H_1   = (nextStates_poly*funs_run.C_H);
Q_1     = (nextStates_poly*funs_run.Q);
V_H_1   = (nextStates_poly*funs_run.V_H);
Y_1     = (nextStates_poly*funs_run.Y);

C_H_prime   = max(C_H_1',1e-2);
Q_prime     = max(Q_1',0);
V_H_prime   = max(V_H_1',1e-2);
Y_prime     = Y_1';

nextVals_run    = cell(4,1);
nextVals_run(1) = {C_H_prime};
nextVals_run(2) = {Q_prime};
nextVals_run(3) = {V_H_prime};
nextVals_run(4) = {Y_prime};
