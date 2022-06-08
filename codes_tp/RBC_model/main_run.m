%% =======================================================================%
%                                                                         %
%   TITLE: Taylor projection for RBC model                                %
%                                                                         %
% ----------------------------------------------------------------------- %
%                                                                         %
%   By: Oskar Arnt Juul and Johannes Poeschl                              %
%   Nationalbanken, Denmark                                               %
%   June, 2022.                                                           %
%                                                                         %
%   Detailed Information:                                                 %
%% ====================================================================== %
%                             Housekeeping                                %
% ----------------------------------------------------------------------- %
clear
clc
close all
%-------------------------------------------------------------------------%
%                        Add working directory                            %
%-------------------------------------------------------------------------%
cd("C:\Users\oskar\Dropbox\GK replication\codes_tp\RBC_model")
addpath("C:\Users\oskar\Dropbox\GK replication\codes_tp\tp_auxiliary")

%-------------------------------------------------------------------------%
%                               Settings                                  %
%-------------------------------------------------------------------------%
opt = struct;

% General
opt.solveModel      = 1;        
opt.order           = 1;        % Order of approximation for Taylor projection, 1-5.
opt.DeltaOrder      = 2;        % Order of approximation for the Delta method, 2 or 3.
opt.NumStrategy     = 1;        % Numerical strategy: 1 for standard, 2 for perturbation implementation.
opt.plotPolicy      = 0;        % Plot policy functions
opt.createTables    = 0;
opt.createFigures   = 0;
opt.createIRFs      = 0;
opt.EulerErrors     = 0;
opt.saveSolution    = 0;



%% =======================================================================%
%                          Structural parameters                          %
%-------------------------------------------------------------------------%
p               =   params;


%% =======================================================================%
%                          Model equations                                %
%-------------------------------------------------------------------------%
model           =   model_equations(params);


%% =======================================================================%
%                          Approximants                                   %
%-------------------------------------------------------------------------%
approximants    =   tp_approximants(model, opt);


%% =======================================================================%
%                          Derivatives                                    %
%-------------------------------------------------------------------------%
Residual        =   derivatives_equilibrium(model, approximants, opt);




%% =======================================================================%
%                      Expectation operator                               %
%-------------------------------------------------------------------------%
Exp_equations   =   delta_method(model,p, opt);


%% =======================================================================%
%                          Solution-algorithm                             %
%-------------------------------------------------------------------------%



%% =======================================================================%
%                          Results                                        %
%-------------------------------------------------------------------------%
