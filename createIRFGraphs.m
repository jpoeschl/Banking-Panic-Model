function hf1 = createIRFGraphs( Stats1,Stats2,Stats3,Stats4,pathName,add )

% nVars = length(Stats1.eventStudy.Properties.RowNames);
nVars = 45;
time = -9:30;

if add.full_pics == 1
    var_set = 1:nVars;
    nRows = 6;
    nCols = 8;   
    
    fileName = 'IRF_full_1';
    
elseif add.paper_pics == 1
    
    var_set = [9 25 18 39 32 19 3 1];
    nRows = 4;
    nCols = 2;   
    
    if add.Levels == 1
        fileName = 'IRF_paper_1';
    else
        fileName = 'IRF_paper_4';
    end
    
elseif add.ccyb_pics == 1
    
    var_set = [9 25 11 6 32 39 3 1];
    nRows = 4;
    nCols = 2;   
    
    fileName = 'IRF_paper_2';
    
elseif add.decomposition_pics == 1
    
    var_set = [14 40 41 19 42 44 11 43 45];
    
    nRows = 3;
    nCols = 3;   
    
    if add.Levels == 1
        fileName = 'IRF_paper_3';
    else
        fileName = 'IRF_paper_5';
    end
    
end

%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Negative Shock IRF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

hf1 = figure;
hf1.Units           = 'centimeters';
hf1.Color           = 'white';
hf1.InnerPosition   = [1 1 21 29.7*0.8];

lineWidth = 2;

Stats1.IRF.Properties.RowNames{40} = 'CRRA';
Stats1.IRF.Properties.RowNames{41} = 'LRR';
Stats1.IRF.Properties.RowNames{42} = 'Liquidity';
Stats1.IRF.Properties.RowNames{44} = 'Risk';
Stats1.IRF.Properties.RowNames{43} = 'SDF';
Stats1.IRF.Properties.RowNames{45} = 'AP';

count = 1;
for ii = var_set

    subplot(nRows,nCols,count)
    if add.Levels == 1
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % IRF 1
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if add.negativeShock == 1
            plot(time,100*Stats1.IRF.IRF_negative(ii,:),'b','LineWidth',lineWidth,'DisplayName','Baseline')
        else
            plot(time,100*Stats1.IRF.IRF_positive(ii,:),'b','LineWidth',lineWidth,'DisplayName','Baseline')
        end

        hold

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % IRF 2
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if add.negativeShock == 1
            plot(time,100*Stats2.IRF.IRF_negative(ii,:),'r--','LineWidth',lineWidth,'DisplayName','No Runs')
        else
            plot(time,100*Stats2.IRF.IRF_positive(ii,:),'r--','LineWidth',lineWidth,'DisplayName','With CCyB')
        end
    elseif add.exo_shock == 1
        
        plot(Stats1.IRF_sunspot.permaShock(ii,:),'b','LineWidth',lineWidth,'DisplayName','Baseline')
        
    else
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % IRF Difference
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if add.negativeShock == 1
            plot(time,100*Stats1.IRF.IRF_negative(ii,:) - 100*Stats2.IRF.IRF_negative(ii,:),'b','LineWidth',lineWidth,'DisplayName','Baseline')
            hold
            plot(time,100*Stats3.IRF.IRF_negative(ii,:) - 100*Stats4.IRF.IRF_negative(ii,:),'r--','LineWidth',lineWidth,'DisplayName','CRRA')
        end
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Title
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    title(strcat(num2str(count),'.','',Stats1.IRF.Properties.RowNames{ii}),'Interpreter','Latex')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % XLabel
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    xlabel('Time (Quarters)','Interpreter','Latex')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % YLabel
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ylabel(Stats1.Format.DataFormat{ii},'Interpreter','Latex') 
    
    count = count + 1;
    
end

hl = legend;
hl.Orientation = 'horizontal';
hl.Position = [0.377705572098908,0.034896863030736,0.247162669859498,0.02227171439105];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Export
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

export_fig(strcat(pathName,'/',fileName),'-pdf')
