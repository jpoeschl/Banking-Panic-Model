function [plot_vals,cell_grid,states_poly] = smolyak_plot(smol_vals,funs,sz_array,varargin)
% smolyak_plot interpolates smolyak coefficients on a rectangular array

nDims = length(sz_array);

% construct the grid vectors
cell_grid = cell(nDims,1);
for ii = 1:nDims
    
    if sz_array(ii) > 1
        
        cell_grid(ii) = {linspace(funs.orig_min(ii),funs.orig_max(ii),sz_array(ii))};
        
    else
        
        cell_grid(ii) = {(funs.orig_min(ii) + funs.orig_max(ii))/2};
        
    end
end

states = zeros(prod(sz_array),nDims);

states(:,1) = repmat(cell_grid{1}',prod(sz_array(2:end)),1);

for ii = 2:nDims-1
    nd_gridvals_1 = kron(cell_grid{ii}',ones(prod(sz_array(1:ii-1)),1));
    states(:,ii) = repmat(nd_gridvals_1,prod(sz_array(ii+1:end)),1);
end

states(:,nDims) = kron(cell_grid{nDims}',ones(prod(sz_array(1:nDims-1)),1));

states_resc = Rescale(states,funs.unit_min,funs.unit_max,funs.orig_min,funs.orig_max);

if isempty(varargin) == 1
    states_poly = Smolyak_Polynomial(states_resc,funs.nDims,funs.max_approx_level,funs.elem);
else
    states_poly = varargin{1};
end

% compute the smolyak coefficients
coeffs = funs.base_poly\smol_vals;

% compute the vectorized smolyak coefficients
vec_plot_vals = states_poly*coeffs;

% reshape into nd output format
if nDims > 1
    plot_vals = squeeze(reshape(vec_plot_vals,sz_array));
else
    plot_vals = vec_plot_vals;
end