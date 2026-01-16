function pols_N = plotPolicyFunctions(funs,pathname,int,steady,p)

var_names = fieldnames(int);

nVars = length(var_names);

fileName = './Figures/PolicyFunctions_GlobalSolution';

uncondStd = sqrt(p.sigma_Z^2/(1-p.rho_Z^2));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Policies as function of bank net worth and productivity
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

n_N = size(int.K_H_prime.Values,1);

pols_N = zeros(n_N,nVars);

N_S_vals1 = linspace(0.75*steady.N_S,1.25*steady.N_S,50);
Z_vals1 = log(p.mu_Z);

N_S_vals2 = steady.N_S;
Z_vals2 = linspace(log(p.mu_Z)-2*uncondStd,log(p.mu_Z)+2*uncondStd,50);

iter = 1;

hf1 = figure;
hf1.Units           = 'centimeters';
hf1.Color           = 'white';
hf1.InnerPosition   = [1 1 21 29.7*0.8];

for ii = [15 2 5 6]
    
    current_var = var_names{ii};
    
    eval(strcat('var_vals = int.',current_var,';'))  
    
    for jj = 1:2
    
    % as a function of N_S
    subplot(4,2,iter)
    
    if jj == 1
        
        if ndims(var_vals.Values) == 2
            plot(N_S_vals1,squeeze(var_vals({N_S_vals1,Z_vals1})));
        else
            plot(N_S_vals1,squeeze(var_vals({N_S_vals1,Z_vals1,0})));
        end
        
        yLim = ylim;

        hl = line(steady.N_S*ones(1,2),yLim);
        hl.Color = 'r';

        ylim(yLim)
        
        xlabel('N^B')
        
        xlim([N_S_vals1(1) N_S_vals1(end)])
    else
        if ndims(var_vals.Values) == 2
            plot(exp(Z_vals2),squeeze(var_vals({N_S_vals2,Z_vals2})));
        else
            plot(exp(Z_vals2),squeeze(var_vals({N_S_vals2,Z_vals2,0})));
        end
        
        yLim = ylim;
            
        hl = line(p.mu_Z*ones(1,2),yLim);
        hl.Color = 'r';

        ylim(yLim)
        
        xlabel('Z')
        
        xlim([min(exp(Z_vals2)) max(exp(Z_vals2))])
    end
    
    title(current_var,'Interpreter','none')

    
    iter = iter + 1;
    
    end
        
end

savefig(fileName)
exportgraphics(hf1,[strcat(fileName) '.pdf'])