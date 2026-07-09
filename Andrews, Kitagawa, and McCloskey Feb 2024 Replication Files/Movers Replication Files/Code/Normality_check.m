function [] = Normality_check(num_CZs,R_cv,level,beta2,weighting,num_draws)

%% Read in the relevant datasets
kfrValues = readtable('Processed_Data.csv');
population = readtable('Population_data.csv');

%% Set parameters
rng(1)

%% Keep largest n (=num_CZs) CZs by population
targeted_czs = top_n_regions(population, 'cz', 'pop2000', num_CZs);

%% 
KS_store=zeros(num_CZs,1);
p_store=zeros(num_CZs,1);
for i = 1:num_CZs
    czTable = kfrValues(kfrValues.cz == targeted_czs(i), :);
    nanTable = isnan(czTable.kfr_pooled_pooled_p25_se) | isnan(czTable.gsmn_math_g3_2013) ...
        | isnan(czTable.poor_share2010);
    czTable(nanTable,:) = [];
    estimates = czTable.kfr_pooled_pooled_p25;
    variance = czTable.kfr_pooled_pooled_p25_se.^2;
    covariates = [czTable.gsmn_math_g3_2013, czTable.poor_share2010];
    W=[covariates, ones(size(covariates,1),1)];
    
    %Construct method of moments estimates for normal distribution parameters
    beta=(W'*W)^-1*W'*estimates;
    resid = estimates - W*beta;
    omega= max(mean(resid.^2)-mean(variance),0).^0.5;
    etahat=[beta;omega];
  
    obj=@(eta) KS_objective(estimates,W,variance,eta);   
    KS_store(i,1)=obj(etahat);
    
    %Compute bootstrap critical values to account for parameter estimation
    bootstrap_draws = KS_bootstrap(W,variance,etahat,1000);
    bootstrap_mean(i,1)=mean(bootstrap_draws);
    p_store(i,1)=mean(bootstrap_draws>KS_store(i,1));
end

KS_rejections_5percent=sum(p_store<0.05)
KS_rejections_1percent=sum(p_store<0.01)

%Correlate KS results with size distortions
try
  load(sprintf('Data/Saved Workspaces/Hist_simulations_numCZs%gR%glevel%gbeta%gweighting%gnum_draws%g.mat',num_CZs,R_cv,level,beta2,weighting,num_draws))
catch
  disp('You first need to do the simulations for this set of parameters.')
end


[rho_KS,pval_KS]=corr(KS_store,Shrinkage_coverage,'type','kendall')
[rho_KS_centered,pval_KS_centered]=corr(KS_store-bootstrap_mean,Shrinkage_coverage,'type','kendall')

end