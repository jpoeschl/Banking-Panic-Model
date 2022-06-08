function p = params
%% -----------------------------------------------------------------------%
%                          Baseline parameters                            %
%-------------------------------------------------------------------------%

p = struct;


% Model parameters
%-------------------------------------------------------------------------%
% Technology
p.rho_Z     = 0.75;                     % Persistence, Technology
p.sigma     = 0.05;                     % Standard deviations of shocks

% Households
p.beta      = 0.96;                     % Household Discount Factor
p.gamma     = 2;                        % Risk aversion

% Firms
p.alpha     = 0.1;                      % Capital share
p.delta     = 0.1;                      % Depreciation rate



% Computational parameters
%-------------------------------------------------------------------------%
p.eps = 1e-3;                           % numerical differentiation


end

