function [ nextVals ] = computeExpectations( nextStates,funs,steady )

n_Z = size(nextStates,1);

% adjust the evaluation point to lie within the grid
nextStates_int = nextStates;
for ii = 1:size(nextStates,2)
    nextStates_int(:,ii) = bound(nextStates(:,ii),funs.orig_min(ii),funs.orig_max(ii));
end

nextStates_unit =  Rescale(nextStates_int,funs.unit_min,funs.unit_max, ...
    funs.orig_min,funs.orig_max);
nextStates_poly = Smolyak_Polynomial(nextStates_unit,funs.nDims, ...
    funs.max_approx_level,funs.elem);

% evaluate the interpolated functions
C_H_1       = (nextStates_poly*funs.C_H);
V_S_1       = (nextStates_poly*funs.V_S);
Q_1         = (nextStates_poly*funs.Q);
V_H_1       = (nextStates_poly*funs.V_H);
Y_1         = (nextStates_poly*funs.Y);

C_H_prime   = max(C_H_1',1e-2);
V_S_prime   = V_S_1';
Q_prime     = max(Q_1',0);
V_H_prime   = max(V_H_1',1e-2);
Y_prime     = max(Y_1',0);

nextVals = cell(5,1);
nextVals(1) = {C_H_prime};
nextVals(2) = {V_S_prime};
nextVals(3) = {Q_prime};
nextVals(4) = {V_H_prime};
nextVals(5) = {Y_prime};