function [] = Split_hist_simulations(num_CZs,R_cv,level,beta,weighting,num_draws,tau)
%% Read in the relevant datasets
kfrValues = readtable('Processed_Data.csv');
population = readtable('Population_data.csv');

%% Set parameters
rng(1)
scaling=1;
c = (1-tau)/tau;

%% Keep largest n (=num_CZs) CZs by population
targeted_czs = top_n_regions(population, 'cz', 'pop2000', num_CZs);

%% Run simulations
target_store=zeros(num_draws,num_CZs);
Naive_est_error=zeros(num_draws,num_CZs);
Naive_containment=zeros(num_draws,num_CZs);
Naive_length=zeros(num_draws,num_CZs);

Cond_est_error=zeros(num_draws,num_CZs);
Cond_containment=zeros(num_draws,num_CZs);
Cond_length=zeros(num_draws,num_CZs);

mobility_SD=zeros(1,num_CZs);
for k=1:num_CZs
    k/num_CZs %To track progress of the script

    czTable = kfrValues(kfrValues.cz == targeted_czs(k), :);
    nanTable = isnan(czTable.kfr_pooled_pooled_p25_se) | isnan(czTable.gsmn_math_g3_2013) ...
        | isnan(czTable.poor_share2010);
    czTable(nanTable,:) = [];
    estimates = czTable.kfr_pooled_pooled_p25;
    variance = czTable.kfr_pooled_pooled_p25_se.^2;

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
    pop=pop(drop==0,:);   

    %We select the top third of tracts
    numTracts = floor(size(estimates,1)/3);
    
    estimates_base_uncentered=estimates; 
    covMatrix=diag(variance);           
    weight=pop/sum(pop);
    mat=(eye(size(estimates,1))-repmat(weight,1,length(estimates)))';

    estimates_base=mat*estimates_base_uncentered; 
    covMatrix=mat*covMatrix*mat';

    mobility_SD(1,k)=std(estimates_base);
    covRt=real(covMatrix^0.5);
    
    parfor n=1:num_draws %parallel computing
        %Add noise    
        estimates=estimates_base+covRt*randn(length(estimates_base),1);  
        
        dev = covRt*randn(length(estimates_base),1);
        estimates1=estimates + sqrt(c)*dev;
        estimates2=estimates - sqrt(c^-1)*dev;

        covMatrix1=(1/tau)*covMatrix;
        covMatrix2=(1/c)*(1/tau)*covMatrix;

        %We select the top third of tracts based on estimates1
        target_tracts1=estimates1>=quantile(estimates1,1-numTracts/length(estimates1));
        
        %Form naive estimates and CI using Y2
        naive_estimate_ss=mean(estimates2(target_tracts1));
        naive_se_ss=sqrt(target_tracts1'*covMatrix2*target_tracts1/sum(target_tracts1)^2);

        %Alternative method from appendix
        naive_estimate1=mean(estimates1(target_tracts1));
        naive_estimate2=mean(estimates2(target_tracts1));

        naive_se1=sqrt(target_tracts1'*covMatrix1*target_tracts1/sum(target_tracts1)^2);
        
        Sigma_Y1=naive_se1^2;
        Sigma_XY1=sum(target_tracts1)^-1*covMatrix1*target_tracts1; 
        Z1=estimates1-Sigma_XY1*Sigma_Y1^-1*naive_estimate1; 
        Zdiffs1=repmat(Z1(target_tracts1),1,length(Z1(target_tracts1==0)))-repmat(Z1(target_tracts1==0)',length(Z1(target_tracts1)),1);
        Sigma_XYdiff=-repmat(Sigma_XY1(target_tracts1),1,length(Sigma_XY1(target_tracts1==0)))+repmat(Sigma_XY1(target_tracts1==0)',length(Sigma_XY1(target_tracts1)),1);
        V_up1=min(Zdiffs1(Sigma_XYdiff>0)./Sigma_XYdiff(Sigma_XYdiff>0))*Sigma_Y1;
        V_lo1=max(Zdiffs1(Sigma_XYdiff<0)./Sigma_XYdiff(Sigma_XYdiff<0))*Sigma_Y1;
        if isempty(V_lo1)==1
            V_lo1=-inf;
        end
        if isempty(V_up1)==1
            V_up1=inf;
        end

        Y_star = naive_estimate1+c*naive_estimate2;

        myfunmed = @(Ytil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil) trunc_cdf_diff_alt_fn(Ytil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
        Ytil = Y_star;
        vartil = naive_se1^2;
        ctil = c;
        boundstil = [V_lo1 V_up1];
        R_cvtil = R_cv;
        leveltil = 0.5;
        funmed = @(null_meantil) myfunmed(Ytil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
        Med_cond = fzero(funmed,Y_star);

        myfunl = @(Ytil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil) trunc_cdf_diff_alt_fn(Ytil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
        Ytil = Y_star;
        vartil = naive_se1^2;
        ctil = c;
        boundstil = [V_lo1 V_up1];
        R_cvtil = R_cv;
        leveltil = level/2;
        funl = @(null_meantil) myfunl(Ytil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
        CI_u_cond = fzero(funl,Y_star);
        
        myfunu = @(Ytil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil) trunc_cdf_diff_alt_fn(Ytil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
        Ytil = Y_star;
        vartil = naive_se1^2;
        ctil = c;
        boundstil = [V_lo1 V_up1];
        R_cvtil = R_cv;
        leveltil = 1-level/2;
        funu = @(null_meantil) myfunu(Ytil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
        CI_l_cond = fzero(funu,Y_star);

        %Save the relevant info from this loop:      
        target=mean(estimates_base(target_tracts1));
        target_store(n,k)=target;
        
        Naive_est_error(n,k)=naive_estimate_ss-target;
        Naive_containment(n,k)=abs(naive_estimate_ss-target)<=1.96*naive_se_ss;
        Naive_length(n,k)=2*1.96*naive_se_ss;     
        
        Cond_est_error(n,k)=Med_cond-target;
        Cond_containment(n,k)=CI_l_cond<=target&&CI_u_cond>=target;
        Cond_length(n,k)=CI_u_cond-CI_l_cond;
        
    end
end

%First histogram 
Naivetarget=mean(target_store)';

%Coverage
Naive_coverage=mean(Naive_containment)';
ET_coverage=mean(Cond_containment)';

%Median CS length
Naive_Med_length=median(Naive_length)';
ET_Med_length=median(Cond_length)';

%Median bias
Naive_bias=median(Naive_est_error)';
Med_bias=median(Cond_est_error)';

%Median absolute error
Naive_AE=median(abs(Naive_est_error));
Med_AE=median(abs(Cond_est_error));

save(sprintf('Data/Saved Workspaces/Split_hist_simulations_numCZs%gR%glevel%gbeta%gweighting%gnum_draws%gtau%g.mat',num_CZs,R_cv,level,beta,weighting,num_draws,tau))
end