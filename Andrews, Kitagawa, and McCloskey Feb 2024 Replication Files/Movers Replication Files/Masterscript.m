%% Add relevant folders to path
clear variables
addpath(genpath('Data'),genpath('Code'),genpath('Figures')); %check

%% Preprocessing
%This function will perform all the preprocessing steps. 
Preprocessing();
fprintf('Preprocessing done \n')

%% Compute workspace for Confidence Interval plots
%The function will generate a dataset with in its name the various parameters:
% -num_CZs: observations in ranking. Default is 50 as in online table 3
% -R_cv; number of replications used for cv computations
% -level: quantile level for quantile-unbiased estimators
% -beta: level of projection CI used in hybrid procedure
% -weighting: must be one of 1,2,3 or 4:
%     - 1 corresponds to no weighting
%     - 2 corresponds to weighting tracts by population in voucher households
%     - 3 corresponds to weighting by number of children in voucher households
%     - 4 corresponds to weighting by number of households with children
CI_computation(50,1000,0.05,0.005,4);
fprintf('CI computation done \n')

%% Generate Confidence Interval Plots
%The function will generate two confidence interval plots: one with Naive,
%Hybrid, EB and Projection, and one with Naive, Conditional and Projection.
%The parameters are the same as in the previous function.
CI_plots(50,1000,0.05,0.005,1);
fprintf('CI plots done \n')


%% Generate simulation draws for Histogram Plots
%The function will generate a dataset with in its name the various parameters:
% -num_CZs: observations in ranking. Default is 50 as in online table 3
% -R_cv; number of replications used for cv computations
% -level: quantile level for quantile-unbiased estimators
% -beta: level of projection CI used in hybrid procedure
% -weighting: must be one of 1,2,3 or 4:
%     - 1 corresponds to no weighting
%     - 2 corresponds to weighting tracts by population in voucher households
%     - 3 corresponds to weighting by number of children in voucher households
%     - 4 corresponds to weighting by number of households with children
% -num_draws: number of simulation draws
Hist_simulations(50,1000,0.05,0.005,4,10^4);
%Hist_simulations(10,100,0.05,0.005,1,10);
fprintf('Hist simulations done \n')

%% Generate Histogram Plots
%The function will generate the 5 histogram plots as in the paper.
%The parameters are the same as in the previous function.
Hist_plots(50,1000,0.05,0.005,4,10^4);
fprintf('Hist plots done \n')

%% Normality Check
%The function will generate the three normality check plots. 
%The parameters are the same as for the function Hist_simulations.
Normality_check(50,1000,0.05,0.005,4,10^4);



