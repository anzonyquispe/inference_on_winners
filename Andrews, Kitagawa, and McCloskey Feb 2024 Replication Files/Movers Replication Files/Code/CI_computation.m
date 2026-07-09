function [] = CI_computation(num_CZs,R_cv,level,beta,weighting)
%% Read in the relevant datasets
kfrValues = readtable('Processed_Data.csv');
population = readtable('Population_data.csv');

%% Set parameters
rng(1)
scaling=1;

%% Keep largest n (=num_CZs) CZs by population
targeted_czs = top_n_regions(population, 'cz', 'pop2000', num_CZs);

%% Create the Confidence regions
Conf_lower_sort=zeros(num_CZs,6);
Conf_upper_sort=zeros(num_CZs,6);
Estimates_sort=zeros(num_CZs,3);
for i = 1:num_CZs
    czTable = kfrValues(kfrValues.cz == targeted_czs(i), :);
    nanTable = isnan(czTable.kfr_pooled_pooled_p25_se) | isnan(czTable.gsmn_math_g3_2013) ...
        | isnan(czTable.poor_share2010);
    czTable(nanTable,:) = [];
    estimates = czTable.kfr_pooled_pooled_p25;
    variance = czTable.kfr_pooled_pooled_p25_se.^2;
    covariates = [czTable.gsmn_math_g3_2013, czTable.poor_share2010];
    
    if weighting == 1
        pop=ones(length(estimates),1);
    elseif weighting == 2
        pop=czTable.voucher_pop;
    elseif weighting == 3
        pop=czTable.voucher_child_pop;
    else
        pop=czTable.voucher_child_households;
    end
        
    %Drop tracts with outlier variance 
    drop=(variance>1);
    estimates=estimates(drop==0,:);
    variance=variance(drop==0,:);
    covariates=covariates(drop==0,:);
    pop=pop(drop==0,:);
    
    %We select the top third of tracts
    numTracts = floor(size(estimates,1)/3);
    target_tracts=estimates>=quantile(estimates,1-numTracts/length(estimates));
    
    %Set target parameter as average over targeted tracts, minus average
    %weighted by number of children in voucher households
    estimates_uncentered=estimates;
    weight=pop/sum(pop);
    mat=(eye(size(estimates,1))-repmat(weight,1,length(estimates)))';
    
    estimates=mat*estimates_uncentered;
    covMatrix=diag(variance); 
    covMatrix=mat*covMatrix*mat';
    
    %Form naive estimates and CI
    naive_estimate=mean(estimates(target_tracts));
    naive_se=sqrt(target_tracts'*covMatrix*target_tracts/sum(target_tracts)^2);
    
    %Form shrinkage estimates and CIs
    weights = 1./variance;
    [pred, resid, ~, ~] = predAndResid(covariates, estimates_uncentered, weights);
        
    [allShrunkValues, shrinkageFactor] = genericShrink(resid', weights, variance);
    shrunkestimates = pred + allShrunkValues;
    shrunkVariance = variance .* shrinkageFactor; %Using fact that posterior variance is equal to shrinkage times signal variance
    shrunk_covMatrix=diag(shrunkVariance);
    
    shrunkestimates_rc=mat*shrunkestimates; %Apply recentering ex-post for shrinkage, to maintain diagonality at shrinkage step
    shrunk_covMatrix_rc=mat*shrunk_covMatrix*mat';
    
    shrinkage_estimate=mean(shrunkestimates_rc(target_tracts));
    shrinkage_se=sqrt(target_tracts'*shrunk_covMatrix_rc*target_tracts/sum(target_tracts)^2);   
    
    %Form projection CIs
    draws=randn(10^3,length(estimates));
    xi=draws*real(covMatrix^0.5);
    xiplus=sort(xi,2,'descend');
    xiplus=mean(xiplus(:,1:numTracts),2);
    ximinus=sort(-xi,2,'descend');
    ximinus=mean(ximinus(:,1:numTracts),2);
    xi=max(xiplus,ximinus);
    proj_crit=quantile(xi,1-level);
    proj_crit_beta=quantile(xi,1-beta); 
    
    %Compute conditional + hybrid estimates and CIs, without recentering
    Sigma_Y=naive_se^2;
    Sigma_XY=numTracts^-1*covMatrix*target_tracts;
    Z=estimates-Sigma_XY*Sigma_Y^-1*naive_estimate;
    Zdiffs=repmat(Z(target_tracts),1,length(Z(target_tracts==0)))-repmat(Z(target_tracts==0)',length(Z(target_tracts)),1);
    Sigma_XYdiff=-repmat(Sigma_XY(target_tracts),1,length(Sigma_XY(target_tracts==0)))+repmat(Sigma_XY(target_tracts==0)',length(Sigma_XY(target_tracts)),1);
    V_up=min(Zdiffs(Sigma_XYdiff>0)./Sigma_XYdiff(Sigma_XYdiff>0))*Sigma_Y;
    V_lo=max(Zdiffs(Sigma_XYdiff<0)./Sigma_XYdiff(Sigma_XYdiff<0))*Sigma_Y;
    if isempty(V_lo)==1
        V_lo=-inf;
    end
    if isempty(V_up)==1
        V_up=inf;
    end

    %conditional estimate and CS
    cond_med_obj=@(mu) (naive_estimate-cond_cv_fn(mu,Sigma_Y,V_lo,V_up,0.5,R_cv));
    cond_median_est=fzero(cond_med_obj,naive_estimate);
    cond_lower_obj=@(mu) (naive_estimate-cond_cv_fn(mu,Sigma_Y,V_lo,V_up,1-level/2,R_cv));
    cond_lower_est=fzero(cond_lower_obj,naive_estimate-1.96*sqrt(Sigma_Y));
    cond_upper_obj=@(mu) (naive_estimate-cond_cv_fn(mu,Sigma_Y,V_lo,V_up,level/2,R_cv));
    cond_upper_est=fzero(cond_upper_obj,naive_estimate+1.96*sqrt(Sigma_Y));
    
    %hybrid estimate and CS
    hyb_level=(level-beta)/(1-beta);
    hyb_med_obj=@(mu) (naive_estimate-hyb_cv_fn(mu,Sigma_Y,V_lo,V_up,0.5,proj_crit_beta,R_cv,naive_estimate));
    hyb_median_est=fzero(hyb_med_obj,naive_estimate);
    hyb_lower_obj=@(mu) (naive_estimate-hyb_cv_fn(mu,Sigma_Y,V_lo,V_up,1-hyb_level/2,proj_crit_beta,R_cv,naive_estimate));
    hyb_lower_est=fzero(hyb_lower_obj,naive_estimate-1.96*sqrt(Sigma_Y));
    hyb_upper_obj=@(mu) (naive_estimate-hyb_cv_fn(mu,Sigma_Y,V_lo,V_up,hyb_level/2,proj_crit_beta,R_cv,naive_estimate));
    hyb_upper_est=fzero(hyb_upper_obj,naive_estimate+1.96*sqrt(Sigma_Y));  
    
    Conf_lower_sort(i,:)=[cond_lower_est NaN hyb_lower_est NaN...
    naive_estimate-proj_crit naive_estimate-1.96*naive_se];
    Shrinkage_CS_lower(i,:)=shrinkage_estimate-1.96*shrinkage_se;
    
    Conf_upper_sort(i,:)=[cond_upper_est NaN hyb_upper_est NaN...
    naive_estimate+proj_crit naive_estimate+1.96*naive_se];
    Shrinkage_CS_upper(i,:)=shrinkage_estimate+1.96*shrinkage_se;
    
    Estimates_sort(i,:)=[cond_median_est hyb_median_est naive_estimate];
    estimatesshrunk_store(i,1)=shrinkage_estimate;
    
    effect_var=var(estimates_uncentered)-mean(variance);
    effect_sd(i,:)=sqrt(effect_var);
end

save(sprintf('Data/Saved Workspaces/CI_computation_numCZs%gR%glevel%gbeta%gweighting%g.mat',num_CZs,R_cv,level,beta,weighting));


end