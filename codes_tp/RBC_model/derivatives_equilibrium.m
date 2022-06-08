function derivatives = derivatives_equilibrium(model, approximants, opt)
%% -----------------------------------------------------------------------%
%                          Model equations                                %
%-------------------------------------------------------------------------%

% Unpack state variables
%-------------------------------------------------------------------------%
syms(model.states(:));


% Inserting approximants
%-------------------------------------------------------------------------%
residual0           =   subs(model.equations, model.controls, [approximants.g;approximants.gp] );


% Taking derivatives
%-------------------------------------------------------------------------%



if opt.order >=1
    residual1_temp = jacobian(residual0,model.states);
end


if opt.order >=2
    residual2_temp = jacobian(residual1_temp(:), model.states);
end


% Construction residual function
%-------------------------------------------------------------------------%
    


% Send output
%-------------------------------------------------------------------------%
derivatives.residual =   1;
end

