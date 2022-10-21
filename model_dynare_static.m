function [residual, g1, g2, g3] = model_dynare_static(y, x, params)
%
% Status : Computes static model for Dynare
%
% Inputs : 
%   y         [M_.endo_nbr by 1] double    vector of endogenous variables in declaration order
%   x         [M_.exo_nbr by 1] double     vector of exogenous variables in declaration order
%   params    [M_.param_nbr by 1] double   vector of parameter values in declaration order
%
% Outputs:
%   residual  [M_.endo_nbr by 1] double    vector of residuals of the static model equations 
%                                          in order of declaration of the equations.
%                                          Dynare may prepend or append auxiliary equations, see M_.aux_vars
%   g1        [M_.endo_nbr by M_.endo_nbr] double    Jacobian matrix of the static model equations;
%                                                       columns: variables in declaration order
%                                                       rows: equations in order of declaration
%   g2        [M_.endo_nbr by (M_.endo_nbr)^2] double   Hessian matrix of the static model equations;
%                                                       columns: variables in declaration order
%                                                       rows: equations in order of declaration
%   g3        [M_.endo_nbr by (M_.endo_nbr)^3] double   Third derivatives matrix of the static model equations;
%                                                       columns: variables in declaration order
%                                                       rows: equations in order of declaration
%
%
% Warning : this file is generated automatically by Dynare
%           from model file (.mod)

residual = zeros( 18, 1);

%
% Model equations
%

lhs =log(y(15));
rhs =(1-params(11))*params(8)+log(y(15))*params(11)+params(13)*x(1);
residual(1)= lhs-rhs;
lhs =log(y(16));
rhs =(1-params(12))*params(9)+log(y(16))*params(12)+params(14)*x(2);
residual(2)= lhs-rhs;
lhs =y(13);
rhs =y(1)^(-params(15));
residual(3)= lhs-rhs;
lhs =y(13);
rhs =y(13)*params(2)*(1+y(8));
residual(4)= lhs-rhs;
lhs =y(7)+params(16)*(y(10)-params(5));
rhs =params(2)*(y(7)+y(9));
residual(5)= lhs-rhs;
lhs =1;
rhs =y(10)+y(11);
residual(6)= lhs-rhs;
lhs =y(4)*y(6);
rhs =params(2)*(params(6)+y(4)*(1-params(6)))*y(5);
residual(7)= lhs-rhs;
lhs =params(10)*y(3);
rhs =y(4);
residual(8)= lhs-rhs;
lhs =y(5);
rhs =(y(7)+y(9))*y(11)-(1+y(8))*y(2);
residual(9)= lhs-rhs;
lhs =y(6);
rhs =(1-params(6))*y(5)+params(17);
residual(10)= lhs-rhs;
lhs =y(2);
rhs =y(6)*(y(3)-1);
residual(11)= lhs-rhs;
lhs =y(9);
rhs =y(15);
residual(12)= lhs-rhs;
lhs =y(7)*y(11);
rhs =y(6)*y(3);
residual(13)= lhs-rhs;
lhs =y(12);
rhs =params(17)+y(15)+(y(15)+1-exp(params(8)))*params(18);
residual(14)= lhs-rhs;
lhs =y(1);
rhs =y(12)-params(16)/2*(y(10)-params(5))^2-params(6)*y(5);
residual(15)= lhs-rhs;
lhs =y(14);
rhs =4*((y(7)+y(9))/y(7)-(1+y(8)));
residual(16)= lhs-rhs;
lhs =y(17);
rhs =(y(7)+y(9))/y(7);
residual(17)= lhs-rhs;
lhs =y(18);
rhs =1+y(8);
residual(18)= lhs-rhs;
if ~isreal(residual)
  residual = real(residual)+imag(residual).^2;
end
if nargout >= 2,
  g1 = zeros(18, 18);

  %
  % Jacobian matrix
  %

  g1(1,15)=1/y(15)-params(11)*1/y(15);
  g1(2,16)=1/y(16)-params(12)*1/y(16);
  g1(3,1)=(-(getPowerDeriv(y(1),(-params(15)),1)));
  g1(3,13)=1;
  g1(4,8)=(-(y(13)*params(2)));
  g1(4,13)=1-params(2)*(1+y(8));
  g1(5,7)=1-params(2);
  g1(5,9)=(-params(2));
  g1(5,10)=params(16);
  g1(6,10)=(-1);
  g1(6,11)=(-1);
  g1(7,4)=y(6)-params(2)*(1-params(6))*y(5);
  g1(7,5)=(-(params(2)*(params(6)+y(4)*(1-params(6)))));
  g1(7,6)=y(4);
  g1(8,3)=params(10);
  g1(8,4)=(-1);
  g1(9,2)=1+y(8);
  g1(9,5)=1;
  g1(9,7)=(-y(11));
  g1(9,8)=y(2);
  g1(9,9)=(-y(11));
  g1(9,11)=(-(y(7)+y(9)));
  g1(10,5)=(-(1-params(6)));
  g1(10,6)=1;
  g1(11,2)=1;
  g1(11,3)=(-y(6));
  g1(11,6)=(-(y(3)-1));
  g1(12,9)=1;
  g1(12,15)=(-1);
  g1(13,3)=(-y(6));
  g1(13,6)=(-y(3));
  g1(13,7)=y(11);
  g1(13,11)=y(7);
  g1(14,12)=1;
  g1(14,15)=(-(1+params(18)));
  g1(15,1)=1;
  g1(15,5)=params(6);
  g1(15,10)=params(16)/2*2*(y(10)-params(5));
  g1(15,12)=(-1);
  g1(16,7)=(-(4*(y(7)-(y(7)+y(9)))/(y(7)*y(7))));
  g1(16,8)=4;
  g1(16,9)=(-(4*1/y(7)));
  g1(16,14)=1;
  g1(17,7)=(-((y(7)-(y(7)+y(9)))/(y(7)*y(7))));
  g1(17,9)=(-(1/y(7)));
  g1(17,17)=1;
  g1(18,8)=(-1);
  g1(18,18)=1;
  if ~isreal(g1)
    g1 = real(g1)+2*imag(g1);
  end
if nargout >= 3,
  %
  % Hessian matrix
  %

  g2 = sparse([],[],[],18,324);
if nargout >= 4,
  %
  % Third order derivatives
  %

  g3 = sparse([],[],[],18,5832);
end
end
end
end
