clear

pathname = '.\Results\EZ_with_runs_no_cr';

load([pathname '\Moments.mat'])

welfare_baseline = Stats.Moments.MeanVal(27);

paramVals = [1.01 1.05 1.1 1.25 1.5];

pathname = '.\Results\EZ_with_runs_with_ccyb_alt';
welfare = zeros(size(paramVals));

for ii = 1:length(paramVals)
    
    load([pathname '\Moments_' num2str(paramVals(ii)) '.mat'])
    
    welfare(ii) = 100*Stats.Moments.MeanVal(27)/welfare_baseline;
    
end

plot(paramVals,welfare)