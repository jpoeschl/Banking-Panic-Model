function pols_new = interpolate_on_new_grid( pols,funs,states,grd,grd_old)

states_resc = Rescale(states,funs.unit_min,funs.unit_max,funs.orig_min,funs.orig_max);
states_resc = bound(states_resc,-1,1); % don't extrapolate!
states_poly = Smolyak_Polynomial(states_resc,funs.nDims,funs.max_approx_level,funs.elem);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% extract the information on the policies from the structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
field_names = fieldnames(pols);

nFields = length(field_names);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% interpolate all policies on the states
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
pols_new = struct;
for jj = 1:nFields

    eval(strcat('old_values=pols.',field_names{jj},';'))

    coeffs = funs.base_poly\old_values;

    new_values = states_poly*coeffs;

    eval(strcat('pols_new.',field_names{jj},'=new_values;'))
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% interpolate all future policies on the shocks
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for jj = 1:nFields
    
    eval(strcat('old_values=pols_new.',field_names{jj},';'))
    
    [nStates,nExo] = size(old_values);

    if nExo > 1
        
        new_values = zeros(nStates,grd.n_Z*grd.n_Xi);
        
       for ii = 1:nStates
          
           new_values(ii,:) = interpolate_on_exo_states(old_values(ii,:),grd,grd_old);
           
       end
       
       eval(strcat('pols_new.',field_names{jj},'=new_values;'))
        
    end
    
end