load('data.mat')

T = length(GDPC1);

log_GDP = log(GDPC1);
log_INV = log(GDPIC1);

constant = ones(T,1);
trend = (1:T)';

X = [constant trend];
Y = log_GDP;

coeff = (X'*X)\(X'*Y);

log_GDP_trend = X*coeff;
log_GDP_cycle = log_GDP - log_GDP_trend;

Y = log_INV;

coeff = (X'*X)\(X'*Y);

log_INV_trend = X*coeff;
log_INV_cycle = log_INV - log_INV_trend;

% log_GDP_trend = hpfilter2(log_GDP,1600);
% log_GDP_cycle = log_GDP - log_GDP_trend;
% 
% log_INV_trend = hpfilter2(log_INV,1600);
% log_INV_cycle = log_INV - log_INV_trend;

X = log_GDP_cycle(1:end-1);
Y = log_GDP_cycle(2:end);

100*corr(X,Y)

100*std(log_GDP_cycle)
100*std(log_INV_cycle)

figure
plot(log_GDP_cycle)
hold
plot(log_INV_cycle)
legend('GDP','Investment')

save(data_detreded


