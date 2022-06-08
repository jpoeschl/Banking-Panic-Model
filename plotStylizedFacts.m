clear

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% THIS FILE NEEDS TO BE CLEANED UP
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

addpath('./Funktionen')
addpath('./Funktionen/Smolyak_Anisotropic_JMMV_2014')
addpath('./Funktionen/CompEcon Toolbox/CEtools')
addpath('./Funktionen/altmany-export_fig-5b3965b')
addpath('./Funktionen/eliduenisch-latexTable-5212622')

load('stylized_facts_data.mat')
load('XLF.mat')
load('potential_GDP.mat')
load('PCECC96.mat')
load('AnnualPotential.mat')
load('actual_hours.mat')
load('BOFA_spread.mat')
load('VIXCLS.mat')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% interpolate annual to quarterly
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

T_Y = length(AnnualPotential.date);

quarterVal_Q = repmat((1:4)',T_Y,1);
yearVal_Q = kron(AnnualPotential.date,ones(4,1));

data_Y = AnnualPotential.nfb_potential_hrs_worked;
data_current = data_Y(2:end,1);
data_lagged = data_Y(1:end-1,1);

data_current_Q = kron(data_current,ones(4,1));
data_lagged_Q = kron(data_lagged,ones(4,1));

weight_current = quarterVal_Q(5:end,1)/4;

data_Q = (1-weight_current).*data_lagged_Q + weight_current.*data_current_Q;

data_Q = [data_lagged(1)*ones(4,1); data_Q];

T_Y_1 = linspace(0,1,T_Y);
T_Q_1 = linspace(0,1,4*T_Y-3);

figure
plot(T_Y_1,data_Y)
hold
plot(T_Q_1,data_Q(4:end))

potential_hours = data_Q;
potential_hours_date = datestr(datenum(yearVal_Q,3*quarterVal_Q,ones(4*T_Y,1)));

hours_gap = 100*(hours_nfb - potential_hours)./potential_hours;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% collapse daily data to quarterly
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Date_D = XLF.Date;
XLF_D = XLF.Close;

T_D = length(XLF_D);

quarterVal_D = quarter(Date_D);
yearVal_D = year(Date_D);

quarterVal_Q = 1:4;
yearVal_Q = min(yearVal_D):max(yearVal_D);

[quarterVal_Q,yearVal_Q] = ndgrid(quarterVal_Q,yearVal_Q);

quarterval_Q = vec(quarterVal_Q);
yearVal_Q = vec(yearVal_Q);

quarterval_Q = quarterval_Q(4:end-1);
yearVal_Q = yearVal_Q(4:end-1);

T_Q = length(yearVal_Q);

XLF_Q = zeros(T_Q,1);

for ii = 1:T_Q
    
%     XLF_Q(ii) = mean(XLF_D(yearVal_D == yearVal_Q(ii) & quarterVal_D == quarterval_Q(ii)));
    XLF_Q(ii) = mean(XLF_D(find(yearVal_D == yearVal_Q(ii) & quarterVal_D == quarterval_Q(ii),1,'last')));
    
end

T_D_1 = linspace(0,1,T_D);
T_Q_1 = linspace(0,1,T_Q);

figure
plot(T_D_1,XLF_D)
hold
plot(T_Q_1,XLF_Q)

XLF_Date_Q = datetime(yearVal_Q,3*quarterval_Q - 2,ones(T_Q,1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% collapse monthly data to quarterly
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

T_M = length(TEDRATE);
T_Q = T_M/3;

quarterVal_M = quarter(observation_date);
yearVal_M = year(observation_date);

quarterVal_Q = 1:4;
yearVal_Q = min(yearVal_M):max(yearVal_M);

[quarterVal_Q,yearVal_Q] = ndgrid(quarterVal_Q,yearVal_Q);

quarterval_Q = vec(quarterVal_Q);
yearVal_Q = vec(yearVal_Q);

RealUncertainty_Q = zeros(T_Q,1);
MacroUncertainty_Q = zeros(T_Q,1);
TEDRATE_Q = zeros(T_Q,1);

for ii = 1:T_Q
    
    MacroUncertainty_Q(ii) = mean(MacroUncertainty(yearVal_M == yearVal_Q(ii) & quarterVal_M == quarterval_Q(ii)));
    RealUncertainty_Q(ii) = mean(RealUncertainty(yearVal_M == yearVal_Q(ii) & quarterVal_M == quarterval_Q(ii)));
    TEDRATE_Q(ii) = mean(TEDRATE(yearVal_M == yearVal_Q(ii) & quarterVal_M == quarterval_Q(ii)));
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% detrended macro aggregates, moments of gdp, output and consumption
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
table_monthly = table(observation_date,TEDRATE,RealUncertainty,MacroUncertainty);

log_GDPC1 = log(GDPC1);
T = length(log_GDPC1);

trend = (1:T)';

X = [ones(T,1) trend trend.^2];
Y = log_GDPC1;
coeff = (X'*X)\(X'*Y);

GDPC1_tr = X*coeff;
% GDPC1_tr = hpfilter2(log_GDPC1,1600);
GDPC1_cy = log_GDPC1 - GDPC1_tr;

log_GDPIC1 = log(GDPIC1);

Y = log_GDPIC1;
coeff = (X'*X)\(X'*Y);

GDPIC1_tr = X*coeff;
% GDPIC1_tr = hpfilter2(log_GDPIC1,1600);
GDPIC1_cy = log_GDPIC1 - GDPIC1_tr;

log_PCECC96 = log(PCECC96);
Y = log_PCECC96;

coeff = (X'*X)\(X'*Y);
PCECC96_tr = X*coeff;
% PCECC96_tr = hpfilter2(log_PCECC96,1600);
PCECC96_cy = log_PCECC96 - PCECC96_tr;

% using potential
GDPC1_tr1 = log(real_potential_gdp(149:280));
GDPC1_cy1 = log_GDPC1 - GDPC1_tr1;

GDPIC1_tr1 = log(real_potential_gdp(149:280)) - log(real_potential_gdp(235)) + log_GDPIC1(87);
GDPIC1_cy1 = log_GDPIC1 - GDPIC1_tr1;

GDPIC1_tr2 = real_potential_gdp(149:280)/real_potential_gdp(235)*GDPIC1(87);
GDPIC1_cy2 = GDPIC1./GDPIC1_tr2 - 1;

Y = GDPIC1_cy1;
coeff = (X'*X)\(X'*Y);
GDPIC1_tr = X*coeff;
GDPIC1_cy3 = Y - GDPIC1_tr;

% using potential


PCECC96_tr1 = log(real_potential_gdp(149:280)) - log(real_potential_gdp(235)) + log_PCECC96(87);
PCECC96_cy1 = log_PCECC96 - PCECC96_tr1;

PCECC96_tr2 = real_potential_gdp(149:280)/real_potential_gdp(235)*PCECC96(87);
PCECC96_cy2 = PCECC96./PCECC96_tr2 - 1;

PCECC96_tr3 = real_potential_gdp(149:280)/real_potential_gdp(221)*PCECC96(73);
PCECC96_cy3 = PCECC96./PCECC96_tr3 - 1;

Y = PCECC96_cy1;
coeff = (X'*X)\(X'*Y);
PCECC96_tr = X*coeff;
PCECC96_cy4 = Y - PCECC96_tr;

figure
subplot(1,3,1)
plot(Date,GDPC1_cy)
hold
plot(Date,GDPC1_cy1)
legend('HP','CBO')

subplot(1,3,2)
plot(Date,GDPIC1_cy)
hold
plot(Date,GDPIC1_cy1)
plot(Date,GDPIC1_cy2)
plot(Date,GDPIC1_cy3)
legend('HP','CBO, log','CBO, \%','CBO, adjusted')

subplot(1,3,3)
plot(Date,PCECC96_cy)
hold
plot(Date,PCECC96_cy2)
plot(Date,PCECC96_cy3)
plot(Date,PCECC96_cy4)
legend('CBO, log','CBO, \%','CBO early date','CBO, adjusted')

StDevs = [std(GDPC1_cy); std(GDPIC1_cy); std(PCECC96_cy)];
Corrs = [1; corr(GDPC1_cy,GDPIC1_cy); corr(PCECC96_cy,GDPC1_cy)];

table(StDevs,Corrs,'RowNames',{'GDP','Investment','Consumption'})

GDPC1_cy = GDPC1_cy1;
GDPIC1_cy = GDPIC1_cy2;
PCECC96_cy = PCECC96_cy2;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

X = [ones(size(TEDRATE)) TEDRATE];
Y = RealUncertainty;

reg = struct;
[reg.b,reg.bint,reg.r,reg.rint,reg.stats] = regress(Y,X);

fittedVals = X*reg.b;

figure
scatter(TEDRATE,MacroUncertainty)
hold
hp = plot(TEDRATE,fittedVals);
xlabel('TED Spread (Pct. p.a.)')
ylabel('Real Uncertainty (Index)')
hl = legend(hp,sprintf('Regression: Y = %6.2f+%6.2fX',reg.b(1),reg.b(2)));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

quarterly_start1 = Date == datetime(2007,10,1);
quarterly_start2 = consumption_date == datetime(2007,10,1);
quarterly_start3 = Date == datetime(2007,1,1);
monthly_start = observation_date == datetime(2007,12,1);

quarterly_stop1 = Date == datetime(2009,4,1);
quarterly_stop2 = consumption_date == datetime(2009,4,1);
quarterly_stop3 = Date == datetime(2008,10,1);
monthly_stop = observation_date == datetime(2008,10,1);

PeakToTrough_Data = [100*(GDPC1(quarterly_stop1) - GDPC1(quarterly_start1))/GDPC1(quarterly_start1); ...
    100*(PCEC96(quarterly_stop2) - PCEC96(quarterly_start2))/PCEC96(quarterly_start2);
    100*(GDPIC1(quarterly_stop1) - GDPIC1(quarterly_start1))/GDPIC1(quarterly_start1);
    TEDRATE(monthly_stop) - TEDRATE(monthly_start);
    (BAAFFRSpread(quarterly_stop3) - BAAFFRSpread(quarterly_start3));
    ]

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Plotting the stylized facts (Figure 1)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Options
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
textOptions = {'Interpreter','Latex'};
plotOptions = {'LineWidth',2};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Data range
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
yearStart = 2000;
yearStop  = 2018;

t2008Q4_Q = 92;
t2008Q4_VIX = 76;

tStart = 11;
tStop  = 20;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stack data series
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dataset = [TEDRATE_Q(t2008Q4_Q-tStart:t2008Q4_Q+tStop) ...
    VIXCLS.VIXCLS(t2008Q4_VIX-tStart:t2008Q4_VIX+tStop) ...
    RealUncertainty_Q(t2008Q4_Q-tStart:t2008Q4_Q+tStop) ...
    BAAFFRSpread(t2008Q4_Q-tStart:t2008Q4_Q+tStop) ...
    GDPIC1_cy(t2008Q4_Q-tStart:t2008Q4_Q+tStop) ...
    GDPC1_cy(t2008Q4_Q-tStart:t2008Q4_Q+tStop)];

variable_names = {'TED Spread','VIX','Jurado et al. (2015) Uncertainty', ...
    'Credit Spreads','Real Investment','Real GDP'};

data_format = {'Pct. p.a.','Index','Index','Pct. p.a.', ...
    'Pct. dev. from trend','Pct. dev. from trend'};

time = Date(t2008Q4_Q-tStart:t2008Q4_Q+tStop);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Number of subplots
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
nRows = 3;
nCols = 2;

hf = figure;
for ii = 1:size(dataset,2)
    subplot(nRows,nCols,ii)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Data series
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    hdata = plot(time,dataset(:,ii),'b',plotOptions{:});
    hold
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Recession shading 
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    yLim = ylim;
    
    xFill = [time(tStart+1-5); time(tStart+1+2); time(tStart+1+2); time(tStart+1-5)];
    yFill = [yLim(1); yLim(1); yLim(2); yLim(2)];
    
    hfill = fill(xFill,yFill,[0.9412    0.9412    0.9412]);
    
    uistack(hdata,'top')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Line at 2008Q4 
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    h1 = line([time(tStart+1) time(tStart+1)],yLim);
    h1.Color = 'k';
    h1.LineWidth = 2;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % ylimit 
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ylim(yLim)
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Title
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    title([num2str(ii) '. ' variable_names{ii}],textOptions{:})
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % ylabel
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ylabel(data_format{ii},textOptions{:})
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Ticks
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    xticks([time(1) time(tStart+1) time(end)])
    xtickformat('QQ-yyyy')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % xlabel
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    xlabel('Time',textOptions{:})

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Legend
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
hl = legend([hdata hfill],'Data','NBER Recession Dates');
hl.Orientation = 'horizontal';
hl.Position = [0.360990750241755,0.02402255588173,0.29039812136869,0.025850339527844];
hl.Interpreter = 'Latex';

set(hf,'Color','white')
hf.Units           = 'centimeters';
hf.InnerPosition   = [1 1 21.59+1 0.66*27.94+1];
export_fig('./Results/Stylized_Facts','-pdf')

close all

save('data_2.mat')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%