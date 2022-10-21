/*
 * Based on code by Johannes Pfeifer
 *
 * This is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * It is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * For a copy of the GNU General Public License,
 * see <http://www.gnu.org/licenses/>.
 */

//****************************************************************************
//Define variables
//****************************************************************************
var 
    C           ${C}$ (long_name='Consumption')
    D           ${D}$ (long_name='Deposits')
    phi_bank    ${\phi_bank}$ (long_name='Bank leverage')
    Omega_bank  ${\phi_bank}$ (long_name='Bank value function')
    N           ${N}$ (long_name='Incumbent bank net worth')
    N_bar       ${N_bar}$ (long_name='Bank net worth')
    Q           ${Q}$ (long_name='Asset price')
    r_D_prime   ${r_D_prime}$ (long_name='Deposit rate')
    r_K         ${r_K}$ (long_name='Rental rate of capital')
    S_H         ${S_H}$ (long_name='End of period capital, households')
    S_B         ${S_B}$ (long_name='End of period capital, banks')
    Y           ${Y}$ (long_name='Output') 
    lambda_bc   ${lamdba_bc}$ (long_name='HH Budget Constraint Multiplier')
    spread      ${spread}$ (long_name='Credit spread')
    A           ${A}$ (long_name='Productivity')
    Z           ${Z}$ (long_name='Capital Quality')
    E_R_K       ${E_R_L}$ (long_name='Expected Return on Capital')
    R_D_prime   ${R_D_prime}$ (long_name='Return on Deposits')
    ;

varexo 
    a0 ${a0}$ (long_name='Productivity Shock')
    z0 ${z0}$ (long_name='Capital Quality Shock')
    ;
    
parameters 
    p_alpha ${\alpha}$ (long_name='Returns to Scale')
    p_beta
    p_gamma 
    p_delta ${\delta}$ (long_name='Depreciation Rate')
    p_zeta
    p_eta
    p_theta
    p_mu_A
    p_mu_Z
    p_psi
    p_rho_A
    p_rho_Z    
    p_sigma_A
    p_sigma_Z
    p_sigma      
    p_chi   
    p_W_B   
    p_W_H
    ;

//****************************************************************************
//Set parameter values
//****************************************************************************
    
// Technology
p_mu_A      = log(0.0126);       // Mean, Productivity
p_rho_A     = 0.95;         // Persistence, Productivity
p_sigma_A   = 0.01;         // Volatility, Productivity

// Households
p_beta      = 0.99;         // Discount Factor
p_gamma     = 1;            // risk aversion
p_sigma     = 1;            // IES
p_chi       = 0.01;       // managerial cost
p_zeta      = 0.065;            // UNUSED: Cutoff in managerial cost    
p_W_H       = 0.045;        // household endowment

// Financial Sector
p_eta       = 0.05;         // exit probability
p_psi       = 0.19;         // divertable asset share
p_W_B       = 0.0011;       // banker's endowment

// Legacy stuff
p_mu_Z = 0;                 // UNUSED: Mean, Capital Quality
p_rho_Z = 0.95;             // UNUSED: Persistence, Capital Quality
p_sigma_Z = 0.01;           // UNUSED: Volatility, Capital Quality
p_delta = 0;                // UNUSED: Deprecation Rate    

//****************************************************************************
// enter the model equations (model-block)
//****************************************************************************
model;
[name='Stationary productivity shock']
log(A) = (1-p_rho_A)*p_mu_A + p_rho_A*log(A(-1)) + p_sigma_A*a0;
[name='Stationary capital quality shock']
log(Z) = (1-p_rho_Z)*p_mu_Z + p_rho_Z*log(Z(-1)) + p_sigma_Z*z0;
[name='Households: budget constraint multiplier']
lambda_bc = C^(-p_sigma);
[name='Households: deposit FOC (r_D_prime)']
lambda_bc=p_beta*lambda_bc(+1)*(1 + r_D_prime);
[dynamic,name='Households: capital FOC (S_H)']
(Q + p_chi*(S_H-p_zeta))*lambda_bc=p_beta*lambda_bc(+1)*(r_K(+1) + Q(+1));
[static,name='Households: capital FOC (S_H)']
(Q + p_chi*(S_H-p_zeta))=p_beta*(r_K + Q);
[name='Capital: Market clearing']
1 = S_H + S_B;
[name='Banks: leverage condition']
Omega_bank*N_bar = p_beta*((p_eta + (1-p_eta)*Omega_bank(+1))*N(+1));
[name='Banks: value function']
p_psi*phi_bank = Omega_bank;
[name='Banks: Incumbent net worth LOM']
N = (r_K + Q)*S_B(-1) - (1 + r_D_prime(-1))*D(-1);
[name='Banks: All bank net worth LOM']
N_bar = (1-p_eta)*N + p_W_B;
[name='Banks: Definition of deposits']
D = (phi_bank - 1)*N_bar;
[name='Firm capital FOC']
r_K = A;
[name='Definition of Leverage']
Q*S_B = phi_bank*N_bar;
[name='Definition of Output']
Y = A + (1 - exp(p_mu_A) + A)*p_W_H + p_W_B;
[name='Aggregate resource constraint (C)']
C = Y - p_chi/2*(S_H - p_zeta)^2 - p_eta*N;
[name='Definition of the Spread']
spread = 4*((r_K(+1) + Q(+1))/Q - (1 + r_D_prime));
[name='Definition of the Expected Return on Capital']
E_R_K = (r_K(+1) + Q(+1))/Q;
[name='Definition of the Gross Deposit Rate']
R_D_prime = 1 + r_D_prime;
end;

//****************************************************************************
//set shock variances
//****************************************************************************
shocks;
    var a0 = 1;
    var z0 = 0;
end;

//****************************************************************************
//set initial values
//****************************************************************************
initval;
    Y=0.0587;
    C=0.0548;
    D=0.6295;
    phi_bank=10;
    N=0.0675;
    N_bar=N;
    Q=1;
    r_D_prime=1/p_beta-1;
    R_D_prime=1/p_beta;
    E_R_K = r_K + (1-p_delta);
    lambda_bc = C^(-p_sigma);
    spread = r_K + (1-p_delta) - (1 + r_D_prime);
    A = exp(p_mu_A);
    r_K=A;
    Z = 1;
    Omega_bank = p_psi*phi_bank;
    S_H = 0.3052;
    S_B = 0.6948;
end;

//****************************************************************************
//check the starting values for the steady state
//****************************************************************************
resid;

//****************************************************************************
// compute steady state given the starting values
//****************************************************************************
steady;

//****************************************************************************
// check Blanchard-Kahn-conditions
//****************************************************************************
check;

//****************************************************************************
// compute policy function at first order, do IRFs and compute moments with HP-filter
//****************************************************************************
stoch_simul(loglinear,order=1) A C S_B phi_bank Q N_bar R_D_prime D E_R_K;