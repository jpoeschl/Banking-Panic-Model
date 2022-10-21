%--------------------------------------------------------------------------
% States
%--------------------------------------------------------------------------
N_S                     = states(1,1);

if p.linear_Z == 0
    Z                       = exp(states(1,2));
else
    Z                       = states(1,2);
end

%--------------------------------------------------------------------------
% Choices
%--------------------------------------------------------------------------
S_H_prime               = choices(1);
C_H                     = choices(2);
Q                       = choices(3);
S_S_prime               = steady.K - S_H_prime;

%--------------------------------------------------------------------------
% Next Period States, No Run
%--------------------------------------------------------------------------
N_S_prime   = nextStates_n2n(:,1)';

if p.linear_Z == 0
    Z_prime     = exp(nextStates_n2n(:,2))';
else
    Z_prime     = nextStates_n2n(:,2)';
end

n_S_prime   = (N_S_prime - p.exoInc)/(1-p.sigma_S);

%--------------------------------------------------------------------------
% Next Period Choices, No Run
%--------------------------------------------------------------------------
C_H_prime               = nextVals{1};
V_S_prime               = nextVals{2};
Q_prime                 = nextVals{3};
V_H_prime               = nextVals{4};
Y_prime                 = nextVals{5};

%--------------------------------------------------------------------------
% Next Period Choices, Run
%--------------------------------------------------------------------------
C_H_prime_star          = nextVals_Run{1};
V_S_prime_star          = nextVals_Run{2};
Q_prime_star            = nextVals_Run{3};
V_H_prime_star          = nextVals_Run{4};
Y_prime_star            = nextVals_Run{5};

%--------------------------------------------------------------------------
% Future run recoveries and probabilities
%--------------------------------------------------------------------------
x_D_prime               = nextDefs{1};
x_D_prime_star          = nextDefs{2};
p_prime                 = nextDefs{3};
p_prime_plus            = nextDefs{4};
p_prime_minus           = nextDefs{5};
x_D_prime_star_plus     = nextDefs{6};
x_D_prime_star_minus    = nextDefs{7};