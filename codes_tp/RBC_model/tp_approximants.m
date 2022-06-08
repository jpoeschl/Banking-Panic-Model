function approximants = tp_approximants(model,opt)
%% -----------------------------------------------------------------------%
%                   Approximants for Taylor projection                    %
%-------------------------------------------------------------------------%

% Read model
%-------------------------------------------------------------------------%
syms(model.states(:));
ny      =   length(model.statesEndo);

% Prepare approximant
%-------------------------------------------------------------------------% 
xhat        =   model.states-model.sss; % Create x-xbar
xhat_degree =   1;


% Approximants, first-order
%-------------------------------------------------------------------------%
if opt.order >= 1
    xhat_degree = [xhat_degree; xhat];
end

% Approximants, second-order
%-------------------------------------------------------------------------%
if opt.order >= 2
   xhat_degree = [xhat_degree; unique(kron(xhat,xhat))];   
end

% Approximants, third-order
%-------------------------------------------------------------------------%
if opt.order == 3
   xhat_degree = [xhat_degree; unique(kron(kron(xhat,xhat),xhat))];   
end
% Approximants, fourth-order
%-------------------------------------------------------------------------%
if opt.order == 4
   xhat_degree = [xhat_degree; unique(kron(kron(kron(xhat,xhat),xhat),xhat))];   

end
% Approximants, fifth-order
%-------------------------------------------------------------------------%
if opt.order == 5
   xhat_degree = [xhat_degree; unique(kron(kron(kron(kron(xhat,xhat),xhat),xhat),xhat))];   
end


% Construct approximants
%-------------------------------------------------------------------------%
G_matrix    =   sym('G',[ny length(xhat_degree)]);
xhat_degree =   subs(xhat_degree, model.sss, [G_matrix(1,1);0]);

g           =   G_matrix*xhat_degree;                   % constructing k'

gp          =   subs(g , model.states, model.statesp);  % constructing k''
gp          =   subs(gp, model.statesp, [g; model.statesExop]); 


% Send output
%-------------------------------------------------------------------------%
approximants.xhat       =   xhat;
approximants.G_matrix   =   G_matrix;
approximants.g          =   g;
approximants.gp         =   gp;

end

