function [] = Hist_simulations(num_CZs,R_cv,level,beta,weighting,num_draws)
%% Read in the relevant datasets
kfrValues = readtable('Processed_Data.csv');
population = readtable('Population_data.csv');

%% Set parameters
rng(1)
scaling=1;

%% Keep largest n (=num_CZs) CZs by population
targeted_czs = top_n_regions(population, 'cz', 'pop2000', num_CZs);

%% Run simulations
target_store=zeros(num_draws,num_CZs);
Naive_est_error=zeros(num_draws,num_CZs);
Naive_containment=zeros(num_draws,num_CZs);
Cond_est_error=zeros(num_draws,num_CZs);
Cond_containment=zeros(num_draws,num_CZs);
Hyb_est_error=zeros(num_draws,num_CZs);
Hybrid_containment=zeros(num_draws,num_CZs);
Shrinkage_est_error=zeros(num_draws,num_CZs);
Shrinkage_containment=zeros(num_draws,num_CZs);
Projection_containment=zeros(num_draws,num_CZs);
Naive_length=zeros(num_draws,num_CZs);
Cond_length=zeros(num_draws,num_CZs);
Hyb_length=zeros(num_draws,num_CZs);
Shrinkage_length=zeros(num_draws,num_CZs);
Projection_length=zeros(num_draws,num_CZs);
mobility_SD=zeros(1,num_CZs);

for k=1:num_CZs
    k/num_CZs %To track progress of the script
    czTable = kfrValues(kfrValues.cz == targeted_czs(k), :);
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
       
    %Set target parameter as average over targeted tracts, minus average
    %weighted by number of children in voucher households
    estimates_base_uncentered=estimates;
    covMatrix=diag(variance);
    covMatrix_uncentered=covMatrix;
    weight=pop/sum(pop);
    mat=(eye(size(estimates,1))-repmat(weight,1,length(estimates)))';

    estimates_base=mat*estimates_base_uncentered;    
    covMatrix=mat*covMatrix*mat';
    
    mobility_SD(1,k)=std(estimates_base);
    covRt=real(covMatrix^0.5);
    
    parfor n=1:num_draws %parallel computing
        %Add noise
        estimates=estimates_base+real(covMatrix_uncentered^0.5)*randn(length(estimates_base),1);  
        
        %We select the top third of tracts
        target_tracts=estimates>=quantile(estimates,1-numTracts/length(estimates));
        
        %Form naive estimates and CI
        naive_estimate=mean(estimates(target_tracts));
        naive_se=sqrt(target_tracts'*covMatrix*target_tracts/sum(target_tracts)^2);
        
        %Form shrinkage estimates and CIs
        weights = 1./variance;
        [pred, resid, ~, ~] = predAndResid(covariates, estimates, weights);
        
        [allShrunkValues, shrinkageFactor] = genericShrink(resid', weights, variance);
        shrunkestimates = pred + allShrunkValues;
        shrunkVariance = variance .* shrinkageFactor; %Using fact that posterior variance is equal to shrinkage times signal variance
        
        shrunk_covMatrix=diag(shrunkVariance);
        shrunkestimates_rc=mat*shrunkestimates;%Apply recentering ex-post for shrinkage, to maintain diagonality at shrinkage step
        shrunk_covMatrix_rc=mat*shrunk_covMatrix*mat';
        
        shrinkage_estimate=mean(shrunkestimates_rc(target_tracts));
        shrinkage_se=sqrt(target_tracts'*shrunk_covMatrix_rc*target_tracts/sum(target_tracts)^2);
            
        shrinkage_target_tracts=shrunkestimates>=quantile(shrunkestimates,1-numTracts/length(shrunkestimates));
                        
        %Form projection CIs
        draws=randn(R_cv,length(estimates));
        xi=draws*covRt;
        xiplus=sort(xi,2,'descend');
        xiplus=mean(xiplus(:,1:numTracts),2);
        ximinus=sort(-xi,2,'descend');
        ximinus=mean(ximinus(:,1:numTracts),2);
        xi=max(xiplus,ximinus);
        proj_crit=quantile(xi,1-level);
        proj_crit_beta=quantile(xi,1-beta);
        
        %Compute conditional + hybrid estimates and CIs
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
        
        target=mean(estimates_base(target_tracts));
        target_store(n,k)=target;
        
        Naive_est_error(n,k)=naive_estimate-target;
        Naive_containment(n,k)=abs(naive_estimate-target)<=1.96*naive_se;
        Naive_length(n,k)=2*1.96*naive_se;
        
        Cond_est_error(n,k)=cond_median_est-target;
        Cond_containment(n,k)=cond_lower_est<=target&&cond_upper_est>=target;
        Cond_length(n,k)=cond_upper_est-cond_lower_est;
        
        Hyb_est_error(n,k)=hyb_median_est-target;
        Hybrid_containment(n,k)=hyb_lower_est<=target&&hyb_upper_est>=target;
        Hyb_length(n,k)=hyb_upper_est-hyb_lower_est;
        
        Shrinkage_est_error(n,k)=shrinkage_estimate-target;
        Shrinkage_containment(n,k)=abs(shrinkage_estimate-target)<=1.96*shrinkage_se;
        Shrinkage_length(n,k)=2*1.96*shrinkage_se;
        
        Projection_containment(n,k)=abs(naive_estimate-target)<=proj_crit;
        Projection_length(n,k)=2*proj_crit;
        
        Shrinkage_target=mean(estimates_base(shrinkage_target_tracts));
    end
    %save backup %Might be useful.
end

%First histogram 
Naivetarget=mean(target_store)';

%Coverage
ET_coverage=mean(Cond_containment)';
Hyb_coverage=mean(Hybrid_containment)';
Proj_coverage=mean(Projection_containment)';
Naive_coverage=mean(Naive_containment)';
Shrinkage_coverage=mean(Shrinkage_containment)';

%Median CS length
ET_Med_length=median(Cond_length)';
Hyb_Med_length=median(Hyb_length)';
Proj_Med_length=median(Projection_length)';
Naive_Med_length=median(Naive_length)';
Shrinkage_Med_length=median(Shrinkage_length)';

%Median bias
Med_bias=median(Cond_est_error)';
Hyb_bias=median(Hyb_est_error)';
Naive_bias=median(Naive_est_error)';
Shrinkage_bias=median(Shrinkage_est_error)';

%Median absolute error
Med_AE=median(abs(Cond_est_error));
Hyb_AE=median(abs(Hyb_est_error));
Naive_AE=median(abs(Naive_est_error));
Shrinkage_AE=median(abs(Shrinkage_est_error));

save(sprintf('Data/Saved Workspaces/Hist_simulations_numCZs%gR%glevel%gbeta%gweighting%gnum_draws%g.mat',num_CZs,R_cv,level,beta,weighting,num_draws))
end