function hf1 = createGraphs( Stats,pathName,add )

load('data_2.mat')

nVars = length(Stats.eventStudy.Properties.RowNames);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Timing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tStart_orig = 100;
tStop_orig = 20;

tStart = 11;
tStop  = 20;

t0 = tStart_orig + 1;

time = datenum(Date(92-tStart:92+tStop))';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

dataVals = nan(39,tStart+tStop+1);

dataVals(39,:) = 100*(VIXCLS.VIXCLS(76-tStart:76+tStop)/VIXCLS.VIXCLS(76-5) - 1);
dataVals(7,:) = 100*(XLF_Q(41-tStart:41+tStop)/XLF_Q(41-5) - 1);
dataVals(18,:) = TEDRATE_Q(92-tStart:92+tStop);
% dataVals(19,:) = BAA10Y(92-tStart:92+tStop);
% dataVals(19,:) = BAMLH0A0HYM2(48-tStart:48+tStop);
dataVals(19,:) = BAAFFRSpread(92-tStart:92+tStop) - BAAFFRSpread(92-5);
dataVals(32,:) =100*(MacroUncertainty_Q(92-tStart:92+tStop)/MacroUncertainty_Q(92-5) - 1);
dataVals(3,:) = 100*GDPIC1_cy(92-tStart:92+tStop);
dataVals(2,:) = 100*PCECC96_cy(92-tStart:92+tStop);
dataVals(1,:) = 100*GDPC1_cy(92-tStart:92+tStop);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Start Figure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

hf1                 = figure;
hf1.Units           = 'centimeters';
hf1.Color           = 'white';
count = 1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Number of subplots
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if add.full_pics == 1
    varset = 1:nVars;
    nRows = 6;
    nCols = 7;   
    hf1.InnerPosition   = [1 1 29.7 21];
    fileName = 'Event_Study_Full';
    legendPos = [0.811857547443215,0.133069957519375,0.082887699419164,0.040983605505088];
elseif add.paper_pics == 1
    varset = [9 25 7 24 18 39 32 19 3 1];
    nRows = 5;
    nCols = 2;
    hf1.InnerPosition   = [1 1 21 29.7*0.8];
    fileName = 'Event_Study_Paper';
    legendPos = [0.334071580975363,0.016362975405783,0.345523324582496,0.032085560753596];
elseif add.CCyB_pics == 1
    varset = [9 25 7 24 18 39 32 19 3 1];
    nRows = 5;
    nCols = 2;
    hf1.InnerPosition   = [1 1 21 29.7*0.8];
    fileName = 'Event_Study_CCyB';
    legendPos = [0.334071580975363,0.016362975405783,0.345523324582496,0.032085560753596];
elseif add.data_pics == 1
    varset = [9 1 2 3 7 19];
    nRows = 3;
    nCols = 2;
    hf1.InnerPosition   = [1 1 21 29.7*0.66];
    fileName = 'Event_Study_Data';
    legendPos = [0.334071580975363,0.016362975405783,0.345523324582496,0.032085560753596];
end

for ii = varset
    subplot(nRows,nCols,count)
    
    hold on
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Shaded quantiles
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if add.showBands == 1
        curve1 = Stats.eventStudy_q05.q05_run(ii,t0-tStart:t0+tStop);
        curve2 = Stats.eventStudy_q95.q95_run(ii,t0-tStart:t0+tStop);

        plot(time, Stats.eventStudy_q05.q05_run(ii,t0-tStart:t0+tStop), 'b', 'LineWidth', 0.5,'HandleVisibility','off');
        plot(time, Stats.eventStudy_q95.q95_run(ii,t0-tStart:t0+tStop), 'b', 'LineWidth', 0.5,'HandleVisibility','off');

        x2 = [time(~isnan(curve1)), fliplr(time(~isnan(curve2)))];

        inBetween = [curve1(~isnan(curve1)), ...
            fliplr(curve2(~isnan(curve2)))];

        fill(x2, inBetween, [0.9412    0.9412    0.9412],'HandleVisibility','off');
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Baseline, with Panics
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    hl1 = plot(time,Stats.eventStudy.avgRun(ii,t0-tStart:t0+tStop),'b--','LineWidth',2,'DisplayName','Panic, Baseline Model');
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Baseline, No Panics
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if add.showNoRun == 1
        hl2 = plot(time,Stats.eventStudyCounterfactual.avgRun(ii,t0-tStart:t0+tStop),'r','LineWidth',2,'DisplayName','No Panic, Baseline Model');
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % CCyB, With Panics
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if add.CCyB_pics == 1
        hl3 = plot(time,Stats.ccyb.avgRun(ii,t0-tStart:t0+tStop),'r','LineWidth',2,'DisplayName','Model with CCyB');
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Data
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if add.showData == 1
        hl4 = plot(time,dataVals(ii,:),'r','LineWidth',2,'DisplayName','Data');
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Title
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    title(Stats.eventStudy.Properties.RowNames{ii},'Interpreter','Latex')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Vertical line at panic
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    yLim = ylim;
    hl5 = line([time(tStart+1) time(tStart+1)],yLim);
    ylim(yLim)
    set(hl5,'Color','k','HandleVisibility','off')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Horizontal line at 0 or steady state
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if strcmp(Stats.Format.DataFormat{ii},'Level') == 0 || ii == 19
        hl6 = line([min(time) max(time)],[0 0]);
    else 
        hl6 = line([min(time) max(time)],100*[1 1]*Stats.Moments.StochSteadyVal(ii));
    end
    set(hl6,'Color','k','Linewidth',1,'LineStyle',':','DisplayName','Stochastic SS')
    count = count + 1;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % XTicks
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    xlim([min(time) max(time)])
    timewindow = 4;
    xticks([time(1+timewindow) time(tStart+1) time(end-timewindow)])
    datetick('x',27,'keeplimits','keepticks')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % YLabel
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ylabel(Stats.Format.DataFormat{ii},'Interpreter','Latex') 
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % XLabel
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    xlabel('Time (Quarters)','Interpreter','Latex')

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Legend
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

hl = legend;

set(hl,'Position',legendPos, ...
    'Orientation','horizontal')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Export
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

export_fig(strcat(pathName,'/',fileName),'-pdf')


end