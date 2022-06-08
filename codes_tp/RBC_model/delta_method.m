function Exp_equations = delta_method(model,params,opt)
%% -----------------------------------------------------------------------%
%                          Delta Method                                   %
%-------------------------------------------------------------------------%

% Read model
%-------------------------------------------------------------------------%
p   =   params;
n   =   length(model.equations);
syms(model.statesExt(:));
sym F(up)


% Zeroth and first-order Delta Method
%-------------------------------------------------------------------------%
for jj = 1:n
    
end


% Second-order Delta Method
%-------------------------------------------------------------------------%
if opt.DeltaOrder >= 2

end

% Third-order Delta Method
%-------------------------------------------------------------------------%
if opt.DeltaOrder >= 3

end



% Send output
%-------------------------------------------------------------------------%
Exp_equations = 1;

end

