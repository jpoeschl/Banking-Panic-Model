function [handle_new,p] = defineFunctionHandle(p)

handle_old = @(x) x + sqrt((x).^2 + 2/p.kappa*(x*p.epsilon + 1));

p.x_val = -0.5;
f_val = handle_old(p.x_val);
df_val = (handle_old(p.x_val + 1e-4) - handle_old(p.x_val-1e-4))/2e-4;

p.c_val = 0.25;
p.a_val = (p.c_val - f_val)/df_val - p.x_val;
p.b_val = df_val*(p.x_val + p.a_val)^2;

handle_new = @(x) (x + sqrt((x).^2 + 2/p.kappa*(x*p.epsilon + 1))).*(x <= p.x_val) ...
    + (p.c_val - p.b_val*1./(p.a_val+x)).*(x > p.x_val);

% v_A_v_E = linspace(-10,1,100);
% 
% O1 = handle_old(v_A_v_E);
% O2 = handle_new(v_A_v_E);
% 
% O3 = (handle_new(v_A_v_E + 1e-4) - handle_new(v_A_v_E - 1e-4))/2e-4;
% 
% figure
% plot(v_A_v_E,O1)
% hold
% plot(v_A_v_E,O2)
%     
% figure
% plot(v_A_v_E,O3)
    