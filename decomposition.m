x1 = Stats.eventStudyCounterfactual.avgRun(35,2:end)/100;

x2 = (1 + Stats.eventStudyCounterfactual.avgRun(36,2:end)/100)./(1 + Stats.eventStudyCounterfactual.avgRun(14,1:end-1)/100);

x3 = (1 + Stats.eventStudyCounterfactual.avgRun(14,1:end-1)/100)./(1 + Stats.eventStudyCounterfactual.avgRun(15,1:end-1)/100);

x4 = (100./Stats.eventStudyCounterfactual.avgRun(11,1:end-1))./(100./Stats.eventStudyCounterfactual.avgRun(11,1:end-1)-1);

x5 = Stats.eventStudyCounterfactual.avgRun(24,2:end)/100;

tStart_orig = 100;
tStop_orig = 20;

tStart = 20;
tStop = 0;

iStart = tStart_orig - tStart + 1;
iStop = tStart_orig + tStop;

collect = [x1; x2; x3; x4; x5];

changes = 100*(log(collect(:,iStop)) - log(collect(:,iStart)));

contribution = 100*changes(1:5)/changes(5);

rowNames = {'Liquidation Discount ($R^{A,*}/R^A$)', ...
    'Realized Firm Credit Spread ($R^A/Q_{-1}/R^{RF}$)', ...
    'Bank Credit Spread ($R^{RF}/R^D$)', ...
    'Bank Leverage ($\phi_{-1}/(\phi_{-1}-1)$)', ...
    'Recovery on Bank Debt ($x^{D*}$)'};

tabDecomp = table(changes,contribution,'RowNames',rowNames);

input                       = struct;
input.dataFormat            = {'%.2f'};
input.booktabs              = 1;
input.tablePlacement        = 'ht';
input.tableColumnAlignment  = 'lrrrrr';
input.data                  = table2array(tabDecomp);
input.tableRowLabels        = tabDecomp.Properties.RowNames;
input.tableColLabels        = tabDecomp.Properties.VariableNames;
input.tableLabel            = 'table_decomposition';
output                      = latexTable(input);

figure
subplot(1,2,1)
plot(100*(log(x1(iStart:iStop)) - log(x1(iStart))))
hold
plot(100*(log(x2(iStart:iStop)) - log(x2(iStart))))
plot(100*(log(x3(iStart:iStop)) - log(x3(iStart))))
plot(100*(log(x4(iStart:iStop)) - log(x4(iStart))))
legend('R^A*/R^A','R^A/R^{RF}','R^{RF}/R^D','\phi/(\phi-1)')

x5_calc = x1.*x2.*x3.*x4;

subplot(1,2,2)
plot(100*(log(x5_calc(iStart:iStop)) - log(x5_calc(iStart))))
hold
plot(100*(log(x5(iStart:iStop)) - log(x5(iStart))))
legend('x^{D*},calculated','x^{D*},actual')