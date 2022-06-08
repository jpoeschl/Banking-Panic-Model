function model = model_equations(params)
%% -----------------------------------------------------------------------%
%                          Model equations                                %
%-------------------------------------------------------------------------%

% Unpack parameters
%-------------------------------------------------------------------------%
p               =   params;

% State and control variables
%-------------------------------------------------------------------------%
syms k kp kpp z zp  % State variables
syms up sig         % Stochastic elements and parameter
syms kbar zbar      % Stochastic steady state
controls        =   [kp; kpp];
states          =   [k; z];
statesp         =  [kp; zp];
statesEndo      =   [k];
statesExt       =   [k; kp; kpp; z; up; sig];
sss             =   [kbar; zbar];

% Auxiliary equations
%-------------------------------------------------------------------------%
zp              =   p.rho_Z*z + sig*up;
Ap              =   exp(zp);
A               =   exp(z);
statesExo       =   z;
statesExop      =   p.rho_Z*z + sig*up;



% Model equations
%-------------------------------------------------------------------------%
equations       =   p.beta*(p.alpha*Ap*kp^(p.alpha-1)+1-p.delta)...
                    ./(Ap*kp^(p.alpha)+(1-p.delta)*kp - kpp)^(p.gamma)...
                    - (A*k^(p.alpha)+(1-p.delta)*k - kp)^(-p.gamma);
            
% Send output
%-------------------------------------------------------------------------%
model.equations =   equations;
model.controls  =   controls;
model.states    =   states;
model.statesp   =   statesp;
model.statesEndo=   statesEndo;
model.statesExo =   statesExo;
model.statesExop=   statesExop;
model.statesExt =   statesExt;
model.sss       =   sss;
end

