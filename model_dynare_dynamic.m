function [residual, g1, g2, g3] = model_dynare_dynamic(y, x, params, steady_state, it_)
%
% Status : Computes dynamic model for Dynare
%
% Inputs :
%   y         [#dynamic variables by 1] double    vector of endogenous variables in the order stored
%                                                 in M_.lead_lag_incidence; see the Manual
%   x         [nperiods by M_.exo_nbr] double     matrix of exogenous variables (in declaration order)
%                                                 for all simulation periods
%   steady_state  [M_.endo_nbr by 1] double       vector of steady state values
%   params    [M_.param_nbr by 1] double          vector of parameter values in declaration order
%   it_       scalar double                       time period for exogenous variables for which to evaluate the model
%
% Outputs:
%   residual  [M_.endo_nbr by 1] double    vector of residuals of the dynamic model equations in order of 
%                                          declaration of the equations.
%                                          Dynare may prepend auxiliary equations, see M_.aux_vars
%   g1        [M_.endo_nbr by #dynamic variables] double    Jacobian matrix of the dynamic model equations;
%                                                           rows: equations in order of declaration
%                                                           columns: variables in order stored in M_.lead_lag_incidence followed by the ones in M_.exo_names
%   g2        [M_.endo_nbr by (#dynamic variables)^2] double   Hessian matrix of the dynamic model equations;
%                                                              rows: equations in order of declaration
%                                                              columns: variables in order stored in M_.lead_lag_incidence followed by the ones in M_.exo_names
%   g3        [M_.endo_nbr by (#dynamic variables)^3] double   Third order derivative matrix of the dynamic model equations;
%                                                              rows: equations in order of declaration
%                                                              columns: variables in order stored in M_.lead_lag_incidence followed by the ones in M_.exo_names
%
%
% Warning : this file is generated automatically by Dynare
%           from model file (.mod)

%
% Model equations
%

residual = zeros(18, 1);
lhs =log(y(20));
rhs =(1-params(11))*params(8)+params(11)*log(y(4))+params(13)*x(it_, 1);
residual(1)= lhs-rhs;
lhs =log(y(21));
rhs =(1-params(12))*params(9)+params(12)*log(y(5))+params(14)*x(it_, 2);
residual(2)= lhs-rhs;
lhs =y(18);
rhs =y(6)^(-params(15));
residual(3)= lhs-rhs;
lhs =y(18);
rhs =params(2)*y(28)*(1+y(13));
residual(4)= lhs-rhs;
lhs =y(18)*(y(12)+params(16)*(y(15)-params(5)));
rhs =params(2)*y(28)*(y(27)+y(26));
residual(5)= lhs-rhs;
lhs =1;
rhs =y(15)+y(16);
residual(6)= lhs-rhs;
lhs =y(9)*y(11);
rhs =params(2)*(params(6)+(1-params(6))*y(24))*y(25);
residual(7)= lhs-rhs;
lhs =params(10)*y(8);
rhs =y(9);
residual(8)= lhs-rhs;
lhs =y(10);
rhs =(y(12)+y(14))*y(3)-(1+y(2))*y(1);
residual(9)= lhs-rhs;
lhs =y(11);
rhs =(1-params(6))*y(10)+params(17);
residual(10)= lhs-rhs;
lhs =y(7);
rhs =y(11)*(y(8)-1);
residual(11)= lhs-rhs;
lhs =y(14);
rhs =y(20);
residual(12)= lhs-rhs;
lhs =y(12)*y(16);
rhs =y(11)*y(8);
residual(13)= lhs-rhs;
lhs =y(17);
rhs =params(17)+y(20)+(y(20)+1-exp(params(8)))*params(18);
residual(14)= lhs-rhs;
lhs =y(6);
rhs =y(17)-params(16)/2*(y(15)-params(5))^2-params(6)*y(10);
residual(15)= lhs-rhs;
lhs =y(19);
rhs =4*((y(27)+y(26))/y(12)-(1+y(13)));
residual(16)= lhs-rhs;
lhs =y(22);
rhs =(y(27)+y(26))/y(12);
residual(17)= lhs-rhs;
lhs =y(23);
rhs =1+y(13);
residual(18)= lhs-rhs;
if nargout >= 2,
  g1 = zeros(18, 30);

  %
  % Jacobian matrix
  %

  g1(1,4)=(-(params(11)*1/y(4)));
  g1(1,20)=1/y(20);
  g1(1,29)=(-params(13));
  g1(2,5)=(-(params(12)*1/y(5)));
  g1(2,21)=1/y(21);
  g1(2,30)=(-params(14));
  g1(3,6)=(-(getPowerDeriv(y(6),(-params(15)),1)));
  g1(3,18)=1;
  g1(4,13)=(-(params(2)*y(28)));
  g1(4,18)=1;
  g1(4,28)=(-(params(2)*(1+y(13))));
  g1(5,12)=y(18);
  g1(5,26)=(-(params(2)*y(28)));
  g1(5,27)=(-(params(2)*y(28)));
  g1(5,15)=y(18)*params(16);
  g1(5,18)=y(12)+params(16)*(y(15)-params(5));
  g1(5,28)=(-(params(2)*(y(27)+y(26))));
  g1(6,15)=(-1);
  g1(6,16)=(-1);
  g1(7,9)=y(11);
  g1(7,24)=(-(params(2)*(1-params(6))*y(25)));
  g1(7,25)=(-(params(2)*(params(6)+(1-params(6))*y(24))));
  g1(7,11)=y(9);
  g1(8,8)=params(10);
  g1(8,9)=(-1);
  g1(9,1)=1+y(2);
  g1(9,10)=1;
  g1(9,12)=(-y(3));
  g1(9,2)=y(1);
  g1(9,14)=(-y(3));
  g1(9,3)=(-(y(12)+y(14)));
  g1(10,10)=(-(1-params(6)));
  g1(10,11)=1;
  g1(11,7)=1;
  g1(11,8)=(-y(11));
  g1(11,11)=(-(y(8)-1));
  g1(12,14)=1;
  g1(12,20)=(-1);
  g1(13,8)=(-y(11));
  g1(13,11)=(-y(8));
  g1(13,12)=y(16);
  g1(13,16)=y(12);
  g1(14,17)=1;
  g1(14,20)=(-(1+params(18)));
  g1(15,6)=1;
  g1(15,10)=params(6);
  g1(15,15)=params(16)/2*2*(y(15)-params(5));
  g1(15,17)=(-1);
  g1(16,12)=(-(4*(-(y(27)+y(26)))/(y(12)*y(12))));
  g1(16,26)=(-(4*1/y(12)));
  g1(16,13)=4;
  g1(16,27)=(-(4*1/y(12)));
  g1(16,19)=1;
  g1(17,12)=(-((-(y(27)+y(26)))/(y(12)*y(12))));
  g1(17,26)=(-(1/y(12)));
  g1(17,27)=(-(1/y(12)));
  g1(17,22)=1;
  g1(18,13)=(-1);
  g1(18,23)=1;

if nargout >= 3,
  %
  % Hessian matrix
  %

  g2 = sparse([],[],[],18,900);
if nargout >= 4,
  %
  % Third order derivatives
  %

  g3 = sparse([],[],[],18,27000);
end
end
end
end
