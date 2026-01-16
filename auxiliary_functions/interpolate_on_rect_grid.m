function int = interpolate_on_rect_grid(funs,pols,grd)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initialize the int struct
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
int = struct;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Query the field names
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fieldNames = fieldnames(pols);

nFields = length(fieldNames);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Define the grid sizes
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

sz_array = ones(1,funs.nDims)*25;

if grd.n_Xi > 1
    exo_array = [grd.n_Z grd.n_Xi];
else
    exo_array = grd.n_Z;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Get the state polynomial and the rectangular grids
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

eval(strcat('raw_pol = pols.',fieldNames{2},';'))

[~,cellVals,states_poly] = smolyak_plot(raw_pol,funs,sz_array);

cell_grid       = cellVals';

if grd.n_Xi > 1
    cell_grid_next  = [cell_grid(:)',{grd.eps_Z},{grd.eps_Xi}];
else
    cell_grid_next  = [cell_grid(:)',{grd.eps_Z}];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Interpolate the functions in a loop
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for ff = 1:nFields
    
    eval(strcat('raw_pol = pols.',fieldNames{ff},';'))
    
    if size(raw_pol,2) == 1    
        
        nd_pol = smolyak_plot(raw_pol,funs,sz_array,states_poly);
        
        int_pol = griddedInterpolant(cell_grid,nd_pol);
        
        eval(strcat('int.',fieldNames{ff},'=int_pol;'))
        
    else
        
        nd_pol    = zeros([sz_array prod(exo_array)]);
        
        otherdims = repmat({':'},1,funs.nDims);
        
        for ii = 1:prod(exo_array)
            
            nd_pol(otherdims{:},ii)    = smolyak_plot(raw_pol(:,ii),funs,sz_array,states_poly);
            
        end
        
        nd_pol    = reshape(nd_pol,[sz_array exo_array]);
        
        int_pol   = griddedInterpolant(cell_grid_next,nd_pol);
        
        eval(strcat('int.',fieldNames{ff},'=int_pol;'))
                
    end
    
end