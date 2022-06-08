clear

load('.\Results\EZ_with_runs_no_cr\Results.mat')
pols_with_runs = pols;

load('.\Results\EZ_no_runs_no_cr\Results.mat')
pols_no_runs = pols;

load('states')

cutoff = 1e-6;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% output - high bank run probability state
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
firstVal = 1;

[x_vals1,index1] = sort([pols_with_runs.Y_prime_star(firstVal,:)';
    pols_with_runs.Y_prime(firstVal,:)'],'ascend');

y_vals1 = [pols_with_runs.p_prime(firstVal,:)'.*grd.Z_prob;
    (1-pols_with_runs.p_prime(firstVal,:)').*grd.Z_prob];

y_vals1 = cumsum(y_vals1(index1));

x_vals1 = x_vals1(y_vals1 > cutoff);
y_vals1 = y_vals1(y_vals1 > cutoff);

exp_dY_tilde = sum(grd.Z_prob'.*pols_with_runs.Y_prime(firstVal,:));

[x_vals2,index2] = sort([pols_no_runs.Y_prime_star(firstVal,:)';
    pols_no_runs.Y_prime(firstVal,:)'],'ascend');

y_vals2 = [pols_no_runs.p_prime(firstVal,:)'.*grd.Z_prob;
    (1-pols_no_runs.p_prime(firstVal,:)').*grd.Z_prob];

y_vals2 = cumsum(y_vals2(index1));

x_vals2 = x_vals2(y_vals2 > cutoff);
y_vals2 = y_vals2(y_vals2 > cutoff);

disp([pols_with_runs.Std_dY(firstVal) pols_no_runs.Std_dY(firstVal)])

x_vals1_adj = x_vals1 - exp_dY_tilde;
x_vals2_adj = x_vals2  - pols_no_runs.Exp_dY(firstVal);

textoptions = {'Interpreter','Latex'};

hf1 = figure;
subplot(1,2,1)
semilogy(x_vals1_adj,y_vals1,'Linewidth',2,'Color','b')
hold
semilogy(x_vals2_adj,y_vals2,'r','Linewidth',2,'LineStyle','--')
% ylim([0 0.05])
hl = legend(sprintf('With panics, Cond. Vol. = %6.2f\\%%',100*pols_with_runs.Std_dY(firstVal)), ...
    sprintf('Without panics, Cond. Vol. = %6.2f\\%%',100*pols_no_runs.Std_dY(firstVal)));
set(hl,'Location','SouthOutside',textoptions{:})
title('Conditional output distribution, high panic probability',textoptions{:})
ylabel('CDF',textoptions{:})
xlabel('$log(Y_{t+1}) - E_t (log(Y_{t+1})|$No Panic$_{t+1})$',textoptions{:})
xlim([min([x_vals1_adj]) max([x_vals1_adj; x_vals2_adj])])
xLim = xlim;

firstVal = 107;

[x_vals1,index1] = sort([pols_with_runs.Y_prime_star(firstVal,:)';
    pols_with_runs.Y_prime(firstVal,:)'],'ascend');

y_vals1 = [pols_with_runs.p_prime(firstVal,:)'.*grd.Z_prob;
    (1-pols_with_runs.p_prime(firstVal,:)').*grd.Z_prob];

y_vals1 = cumsum(y_vals1(index1));

x_vals1 = x_vals1(y_vals1 > cutoff);
y_vals1 = y_vals1(y_vals1 > cutoff);

exp_dY_tilde = sum(grd.Z_prob'.*pols_with_runs.Y_prime(firstVal,:));

[x_vals2,index2] = sort([pols_no_runs.Y_prime_star(firstVal,:)';
    pols_no_runs.Y_prime(firstVal,:)'],'ascend');

y_vals2 = [pols_no_runs.p_prime(firstVal,:)'.*grd.Z_prob;
    (1-pols_no_runs.p_prime(firstVal,:)').*grd.Z_prob];

y_vals2 = cumsum(y_vals2(index1));

x_vals2 = x_vals2(y_vals2 > cutoff);
y_vals2 = y_vals2(y_vals2 > cutoff);

disp([pols_with_runs.Std_dY(firstVal) pols_no_runs.Std_dY(firstVal)])

x_vals1_adj = x_vals1 - exp_dY_tilde;
x_vals2_adj = x_vals2  - pols_no_runs.Exp_dY(firstVal);

textoptions = {'Interpreter','Latex'};

subplot(1,2,2)
semilogy(x_vals1_adj,y_vals1,'Linewidth',2,'Color','b')
hold
semilogy(x_vals2_adj,y_vals2,'r--','Linewidth',2)
% ylim([0 0.05])
hl = legend(sprintf('With panics, Cond. Vol. = %6.2f\\%%',100*pols_with_runs.Std_dY(firstVal)), ...
    sprintf('Without panics, Cond. Vol. = %6.2f\\%%',100*pols_no_runs.Std_dY(firstVal)));
set(hl,'Location','SouthOutside',textoptions{:})
title('Conditional output distribution, low panic probability',textoptions{:})
ylabel('CDF',textoptions{:})
xlabel('$log(Y_{t+1}) - E_t (log(Y_{t+1})|$No Panic$_{t+1})$',textoptions{:})
xlim(xLim)

hf1.Units           = 'centimeters';
hf1.InnerPosition   = [1 1 21.59+1 0.4*27.94+1];
set(hf1,'Color','white')
export_fig('./Results/Conditional_Output_Distribution_low','-pdf')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% return on capital - high bank run probability state
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
firstVal = 1;

[x_vals1,index1] = sort([pols_with_runs.R_K_prime_star(firstVal,:)';
    pols_with_runs.R_K_prime(firstVal,:)'],'ascend');

y_vals1 = [pols_with_runs.p_prime(firstVal,:)'.*grd.Z_prob;
    (1-pols_with_runs.p_prime(firstVal,:)').*grd.Z_prob];

y_vals1 = cumsum(y_vals1(index1));

x_vals1 = x_vals1(y_vals1 > cutoff);
y_vals1 = y_vals1(y_vals1 > cutoff);

exp_dY_tilde = sum(grd.Z_prob'.*pols_with_runs.R_K_prime(firstVal,:));

[x_vals2,index2] = sort([pols_no_runs.R_K_prime_star(firstVal,:)';
    pols_no_runs.R_K_prime(firstVal,:)'],'ascend');

y_vals2 = [pols_no_runs.p_prime(firstVal,:)'.*grd.Z_prob;
    (1-pols_no_runs.p_prime(firstVal,:)').*grd.Z_prob];

y_vals2 = cumsum(y_vals2(index1));

x_vals2 = x_vals2(y_vals2 > cutoff);
y_vals2 = y_vals2(y_vals2 > cutoff);

disp([pols_with_runs.Std_dY(firstVal) pols_no_runs.Std_dY(firstVal)])

x_vals1_adj = x_vals1 - exp_dY_tilde;
x_vals2_adj = x_vals2  - pols_no_runs.Exp_R_K_prime(firstVal);

textoptions = {'Interpreter','Latex'};

hf1 = figure;
subplot(1,2,1)
semilogy(x_vals1_adj,y_vals1,'Linewidth',2,'Color','b')
hold
semilogy(x_vals2_adj,y_vals2,'r--','Linewidth',2)
% ylim([0 0.05])
hl = legend(sprintf('With panics, VIX = %6.2f',pols_with_runs.VIX(firstVal)), ...
    sprintf('Without panics, VIX = %6.2f',pols_no_runs.VIX(firstVal)));
set(hl,'Location','SouthOutside',textoptions{:})
title('Conditional return distribution, high panic probability',textoptions{:})
ylabel('CDF',textoptions{:})
xlabel('$R_{t+1}^A/Q - E_t (R_{t+1}^A/Q |$No Panic$_{t+1})$',textoptions{:})
xlim([min([x_vals1_adj]) max([x_vals1_adj; x_vals2_adj])])
xLim = xlim;

firstVal = 107;

[x_vals1,index1] = sort([pols_with_runs.R_K_prime_star(firstVal,:)';
    pols_with_runs.R_K_prime(firstVal,:)'],'ascend');

y_vals1 = [pols_with_runs.p_prime(firstVal,:)'.*grd.Z_prob;
    (1-pols_with_runs.p_prime(firstVal,:)').*grd.Z_prob];

y_vals1 = cumsum(y_vals1(index1));

x_vals1 = x_vals1(y_vals1 > cutoff);
y_vals1 = y_vals1(y_vals1 > cutoff);

exp_dY_tilde = sum(grd.Z_prob'.*pols_with_runs.R_K_prime(firstVal,:));

[x_vals2,index2] = sort([pols_no_runs.R_K_prime_star(firstVal,:)';
    pols_no_runs.R_K_prime(firstVal,:)'],'ascend');

y_vals2 = [pols_no_runs.p_prime(firstVal,:)'.*grd.Z_prob;
    (1-pols_no_runs.p_prime(firstVal,:)').*grd.Z_prob];

y_vals2 = cumsum(y_vals2(index1));

x_vals2 = x_vals2(y_vals2 > cutoff);
y_vals2 = y_vals2(y_vals2 > cutoff);

disp([pols_with_runs.Std_dY(firstVal) pols_no_runs.Std_dY(firstVal)])

x_vals1_adj = x_vals1 - exp_dY_tilde;
x_vals2_adj = x_vals2  - pols_no_runs.Exp_R_K_prime(firstVal);

textoptions = {'Interpreter','Latex'};

subplot(1,2,2)
semilogy(x_vals1_adj,y_vals1,'Linewidth',2,'Color','b')
hold
semilogy(x_vals2_adj,y_vals2,'r','Linewidth',2,'LineStyle','--')
% ylim([0 0.05])
hl = legend(sprintf('With panics, VIX = %6.2f',pols_with_runs.VIX(firstVal)), ...
    sprintf('Without panics, VIX = %6.2f',pols_no_runs.VIX(firstVal)));
set(hl,'Location','SouthOutside',textoptions{:})
title('Conditional return distribution, low panic probability',textoptions{:})
ylabel('CDF',textoptions{:})
xlabel('$R_{t+1}^A/Q - E_t (R_{t+1}^A/Q |$No Panic$_{t+1})$',textoptions{:})
xlim(xLim)

hf1.Units           = 'centimeters';
hf1.InnerPosition   = [1 1 21.59+1 0.4*27.94+1];
set(hf1,'Color','white')
export_fig('./Results/Conditional_Return_Distribution_low','-pdf')
