clc
clear;
rng(1)

%%%%%%%%%%%%%%This code calculates coverage probabilities and various length
%%%%%%%%%%%%%%ratios of different Split-Sample CIs and bias and absolute error values of different Split-Sample estimators 
%%%%%%%%%%%%%for simulations calibrated to the JobStart data

load Sigma_js%Sigma_interval%Sigma_threshold %  %%%%Input calibrated covariance matrix
load mu_js%mu_interval%mu_threshold %   %%%%%%%Input calibrated mean vector
%mu_n = mu_n/1e05;
%mu_n = 2*mu_n;
%Sigma_n = Sigma_n/1e10;

SS_frac = 1/2;%fraction of original sample used for estimation of argmax
num_pol = size(Sigma_n,1); %number of policies
R = 10000;%10000;%5000000;% %number of replications
R_cv = 1000;%10000;% %number of replications used for cv computations
level = 0.05; %nominal level of test
pd = makedist('Normal');
norm_quant = icdf(pd,level/2);

Sigma_SS1 = (SS_frac^(-1))*Sigma_n;
Sigma_SS2 = (SS_frac/(1-SS_frac))*Sigma_SS1;

scaling = [0:0.1:2.5]';%-0.5;%[0.1:0.1:0.4];%[-0.5:0.1:-0.1];%-0.25;%
quants_CI_SS_length = zeros(5,length(scaling));
quants_CI_SS_cond_length = zeros(5,length(scaling));
CI_SS_cov_prob = zeros(1,length(scaling));
CI_SS_cond_cov_prob = zeros(1,length(scaling));
quants_AE_SS = zeros(5,length(scaling));
quants_AE_SS_cond = zeros(5,length(scaling));
med_bias_SS = zeros(1,length(scaling));
med_bias_SS_cond = zeros(1,length(scaling));
exceed_prob_diff_SS = zeros(1,length(scaling));
exceed_prob_diff_SS_cond = zeros(1,length(scaling));
quants_true_abs_diff_full = zeros(5,length(scaling));
quants_true_abs_diff_SS = zeros(5,length(scaling));
mean_true_abs_diff_full = zeros(1,length(scaling));
mean_true_abs_diff_SS = zeros(1,length(scaling));

Z_norm1 = mvnrnd(0*mu_n,Sigma_SS1,R);
Z_norm2 = mvnrnd(0*mu_n,Sigma_SS2,R);
Z_norm = mvnrnd(0*mu_n,Sigma_n,R);

for j=1:length(scaling)
mean_vec = scaling(j)*mu_n;%zeros(num_pol,1);%[0;-100000*ones(num_pol-1,1)];%  %%%%%%mean vector
[M_true, ind_true] = max(mean_vec);
X1 = repmat(mean_vec',R,1)+Z_norm1;
X2 = repmat(mean_vec',R,1)+Z_norm2;
X = repmat(mean_vec',R,1)+Z_norm;

V_minus = zeros(R,1);
V_plus = zeros(R,1);
CI_u_SS = zeros(R,1);
CI_l_SS = zeros(R,1);
CI_u_SS_cond = zeros(R,1);
CI_l_SS_cond = zeros(R,1);
CI_contain_SS = zeros(R,1);
CI_contain_SS_cond = zeros(R,1);
est_SS = zeros(R,1);
est_SS_cond = zeros(R,1);
pseudo_true = zeros(R,1);
true_abs_diff_full = zeros(R,1);
true_abs_diff_SS = zeros(R,1);

parfor r=1:R
    Z_minus = [];
    Z_plus = [];
    [M, ind] = max(X1(r,:));
    [M_full, ind_full] = max(X(r,:));
    true_abs_diff_full(r) = abs(mean_vec(ind_full)-M_true);
    true_abs_diff_SS(r) = abs(mean_vec(ind)-M_true);
    Z = X1(r,:)-(Sigma_SS1(ind,:)/Sigma_SS1(ind,ind))*M;
    for j=1:num_pol
        if Sigma_SS1(j,ind)<Sigma_SS1(ind,ind)
            Z_minus = [Z_minus,Sigma_SS1(ind,ind)*Z(j)/(Sigma_SS1(ind,ind)-Sigma_SS1(j,ind))];
        end;
        if Sigma_SS1(j,ind)>Sigma_SS1(ind,ind)
            Z_plus = [Z_plus,Sigma_SS1(ind,ind)*Z(j)/(Sigma_SS1(ind,ind)-Sigma_SS1(j,ind))];
        end;
    end;
    if isempty(Z_minus)
        V_minus(r) = -Inf;
    else
        V_minus(r) = max(Z_minus);
    end;
    if isempty(Z_plus)
        V_plus(r) = Inf;
    else
        V_plus(r) = min(Z_plus);
    end;
    
    %%%%Compuate standard split-sample CI
    CI_l_SS(r) = X2(r,ind)+norm_quant*sqrt(Sigma_SS2(ind,ind));
    CI_u_SS(r) = X2(r,ind)-norm_quant*sqrt(Sigma_SS2(ind,ind));
    
    %%%%%%%Compute standard split-sample estimator
    est_SS(r) = X2(r,ind);
    
    %%%%Compute equal-tailed conditional CI
    myfunl = @(Xtil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil) trunc_cdf_diff_alt_fn(Xtil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
    Xtil = X1(r,ind)+((1-SS_frac)/SS_frac)*X2(r,ind);
    vartil = Sigma_SS1(ind,ind);
    ctil = (1-SS_frac)/SS_frac;
    boundstil = [V_minus(r) V_plus(r)];
    R_cvtil = R_cv;
    leveltil = level/2;
    funl = @(null_meantil) myfunl(Xtil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
    CI_u_SS_cond(r) = fzero(funl,X1(r,ind)+((1-SS_frac)/SS_frac)*X2(r,ind));
    
    myfunu = @(Xtil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil) trunc_cdf_diff_alt_fn(Xtil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
    Xtil = X1(r,ind)+((1-SS_frac)/SS_frac)*X2(r,ind);
    vartil = Sigma_SS1(ind,ind);
    ctil = (1-SS_frac)/SS_frac;
    boundstil = [V_minus(r) V_plus(r)];
    R_cvtil = R_cv;
    leveltil = 1-level/2;
    funu = @(null_meantil) myfunu(Xtil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
    CI_l_SS_cond(r) = fzero(funu,X1(r,ind)+((1-SS_frac)/SS_frac)*X2(r,ind));
    
    %%%%%%%%%%%%Compute conditional quantile-unbiased estimator
    myfunl = @(Xtil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil) trunc_cdf_diff_alt_fn(Xtil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
    Xtil = X1(r,ind)+((1-SS_frac)/SS_frac)*X2(r,ind);
    vartil = Sigma_SS1(ind,ind);
    ctil = (1-SS_frac)/SS_frac;
    boundstil = [V_minus(r) V_plus(r)];
    R_cvtil = R_cv;
    leveltil = 1/2;
    funl = @(null_meantil) myfunl(Xtil,null_meantil,vartil,ctil,boundstil,leveltil,R_cvtil);
    est_SS_cond(r) = fzero(funl,X1(r,ind)+((1-SS_frac)/SS_frac)*X2(r,ind));
    
    %Coverage calculations
    CI_contain_SS(r) = (CI_l_SS(r)<mean_vec(ind)).*(mean_vec(ind)<CI_u_SS(r));
    CI_contain_SS_cond(r) = (CI_l_SS_cond(r)<mean_vec(ind)).*(mean_vec(ind)<CI_u_SS_cond(r));
    
    pseudo_true(r) = mean_vec(ind);
end;

%Compute length quantiles of different CIs
CI_SS_length = sort(CI_u_SS-CI_l_SS);
quants_CI_SS_length(:,j) = [CI_SS_length(round(0.05*R));CI_SS_length(round(0.25*R));CI_SS_length(round(0.5*R));CI_SS_length(round(0.75*R));CI_SS_length(round(0.95*R))];
CI_SS_cond_length = sort(CI_u_SS_cond-CI_l_SS_cond);
quants_CI_SS_cond_length(:,j) = [CI_SS_cond_length(round(0.05*R));CI_SS_cond_length(round(0.25*R));CI_SS_cond_length(round(0.5*R));CI_SS_cond_length(round(0.75*R));CI_SS_cond_length(round(0.95*R))];

%Compute unconditional coverage probabilities of different CIs
CI_SS_cov_prob(j) = mean(CI_contain_SS);
CI_SS_cond_cov_prob(j) = mean(CI_contain_SS_cond);

%Compute absolute deviation quantiles for different estimators
AE_SS = sort(abs((est_SS-pseudo_true)));
quants_AE_SS(:,j) = [AE_SS(round(0.05*R));AE_SS(round(0.25*R));AE_SS(round(0.5*R));AE_SS(round(0.75*R));AE_SS(round(0.95*R))];
AE_SS_cond = sort(abs((est_SS_cond-pseudo_true)));
quants_AE_SS_cond(:,j) = [AE_SS_cond(round(0.05*R));AE_SS_cond(round(0.25*R));AE_SS_cond(round(0.5*R));AE_SS_cond(round(0.75*R));AE_SS_cond(round(0.95*R))];

%Compute two different median biasedness measures for different estimators
med_bias_SS(j) = median((est_SS-pseudo_true));
med_bias_SS_cond(j) = median((est_SS_cond-pseudo_true));
exceed_prob_diff_SS(j) = mean(est_SS>pseudo_true)-0.5;
exceed_prob_diff_SS_cond(j) = mean(est_SS_cond>pseudo_true)-0.5;

%Compute quantities comparing differences between mean at estimated best
%and truth
mean_true_abs_diff_full(j) = mean(true_abs_diff_full);
mean_true_abs_diff_SS(j) = mean(true_abs_diff_SS);
true_abs_diff_full = sort(true_abs_diff_full);
true_abs_diff_SS = sort(true_abs_diff_SS);
quants_true_abs_diff_full(:,j) = [true_abs_diff_full(round(0.05*R));true_abs_diff_full(round(0.25*R));true_abs_diff_full(round(0.5*R));true_abs_diff_full(round(0.75*R));true_abs_diff_full(round(0.95*R))];
quants_true_abs_diff_SS(:,j) = [true_abs_diff_SS(round(0.05*R));true_abs_diff_SS(round(0.25*R));true_abs_diff_SS(round(0.5*R));true_abs_diff_SS(round(0.75*R));true_abs_diff_SS(round(0.95*R))];
end;




