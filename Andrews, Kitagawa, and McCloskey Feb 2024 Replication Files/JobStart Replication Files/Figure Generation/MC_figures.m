clc
clear;
rng(1)

%%%%%%%%%%%%%%This code calculates coverage probabilities and various length
%%%%%%%%%%%%%%ratios of different CIs and bias and absolute error values of different estimators 
%%%%%%%%%%%%%for simulations calibrated to the JobStart data

load Sigma_js%Sigma_interval%Sigma_threshold %  %%%%Input calibrated covariance matrix
load mu_js%mu_interval%mu_threshold %   %%%%%%%Input calibrated mean vector
%mu_n = mu_n/1e05;
%mu_n = 2*mu_n;
%Sigma_n = Sigma_n/1e10;

num_pol = size(Sigma_n,1); %number of policies
R = 10000;%5000000;% %number of replications
R_cv = 1000;%10000; %number of replications used for cv computations
level = 0.05; %nominal level of test
beta = level/10;%level of projection CI used in hybrid procedure
gamma = 1-(1-level)/(1-beta);%level of conditional hybrid CI
pd = makedist('Normal');
norm_quant = icdf(pd,level/2);
[M_true, ind_true] = max(mu_n);

vars = diag(Sigma_n);
X = mvnrnd(mu_n,Sigma_n,R_cv);
max_abs_t = max(abs(X-repmat(mu_n',R_cv,1))./repmat(sqrt(vars)',R_cv,1),[],2);
sort_max_abs = sort(max_abs_t);
CV_LF_u = sort_max_abs(round(R_cv*(1-level)));
CV_LF_l = -CV_LF_u;
CV_LF_bet = sort_max_abs(round(R_cv*(1-beta)));

scaling = [0:0.1:2.5]';%-0.5;%
quants_CI_naive_length = zeros(5,length(scaling));
quants_CI_LF_length = zeros(5,length(scaling));
quants_CI_length = zeros(5,length(scaling));
quants_CI_length_opt = zeros(5,length(scaling));
quants_CI_length_cond = zeros(5,length(scaling));
quants_CI_length_cond_opt = zeros(5,length(scaling));
CI_LF_cov_prob = zeros(1,length(scaling));
CI_naive_cov_prob = zeros(1,length(scaling));
CI_cov_prob = zeros(1,length(scaling));
CI_cov_prob_opt = zeros(1,length(scaling));
CI_cov_prob_cond = zeros(1,length(scaling));
CI_cov_prob_cond_opt = zeros(1,length(scaling));
CI_LF_cov_prob_condl = zeros(1,length(scaling));
CI_naive_cov_prob_condl = zeros(1,length(scaling));
CI_cov_prob_condl = zeros(1,length(scaling));
CI_cov_prob_opt_condl = zeros(1,length(scaling));
CI_cov_prob_cond_condl = zeros(1,length(scaling));
CI_cov_prob_cond_opt_condl = zeros(1,length(scaling));
quants_AE = zeros(5,length(scaling));
quants_AE_hyb = zeros(5,length(scaling));
quants_AE_naive = zeros(5,length(scaling));
med_bias = zeros(1,length(scaling));
med_bias_hyb = zeros(1,length(scaling));
med_bias_naive = zeros(1,length(scaling));
exceed_prob_diff = zeros(1,length(scaling));
exceed_prob_diff_hyb = zeros(1,length(scaling));
exceed_prob_diff_naive = zeros(1,length(scaling));

eff_reps_condl = zeros(1,length(scaling));

Z_norm = mvnrnd(0*mu_n,Sigma_n,R);

for j=1:length(scaling)
mean_vec = scaling(j)*mu_n;%zeros(num_pol,1);%[0;-100000*ones(num_pol-1,1)];%  %%%%%%mean vector
X = repmat(mean_vec',R,1)+Z_norm;%mvnrnd(mean_vec,Sigma_n,R);

V_minus = zeros(R,1);
V_plus = zeros(R,1);
CI_LF_l = zeros(R,1);
CI_LF_u = zeros(R,1);
CI_u = zeros(R,1);
CI_l = zeros(R,1);
CI_u_opt = zeros(R,1);
CI_l_opt = zeros(R,1);
CI_u_cond = zeros(R,1);
CI_l_cond = zeros(R,1);
CI_u_cond_opt = zeros(R,1);
CI_l_cond_opt = zeros(R,1);
CI_u_naive = zeros(R,1);
CI_l_naive = zeros(R,1);
CI_LF_contain = zeros(R,1);
CI_contain_cond = zeros(R,1);
CI_contain_cond_opt = zeros(R,1);
CI_contain = zeros(R,1);
CI_contain_opt = zeros(R,1);
CI_contain_naive = zeros(R,1);
est_cond = zeros(R,1);
est_hyb = zeros(R,1);
est_naive = zeros(R,1);
pseudo_true = zeros(R,1);
ind_winner = zeros(R,1);

parfor r=1:R
    Z_minus = [];
    Z_plus = [];
    [M, ind] = max(X(r,:));
    ind_winner(r) = ind;
    null_mean = mean_vec(ind);
    Z = X(r,:)-(Sigma_n(ind,:)/Sigma_n(ind,ind))*M;
    for j=1:num_pol
        if Sigma_n(j,ind)<Sigma_n(ind,ind)
            Z_minus = [Z_minus,Sigma_n(ind,ind)*Z(j)/(Sigma_n(ind,ind)-Sigma_n(j,ind))];
        end;
        if Sigma_n(j,ind)>Sigma_n(ind,ind)
            Z_plus = [Z_plus,Sigma_n(ind,ind)*Z(j)/(Sigma_n(ind,ind)-Sigma_n(j,ind))];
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
    %%%%Compuate projection CI
    CI_LF_u(r) = M+sqrt(Sigma_n(ind,ind))*CV_LF_u;
    CI_LF_l(r) = M+sqrt(Sigma_n(ind,ind))*CV_LF_l;
    
    CV_LF_bet_sig = sqrt(Sigma_n(ind,ind))*CV_LF_bet;
    
    %%%%Compuate equal-tailed hybrid CI
    myfunl = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil) (Mtil-cvl_hyb_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil));
    Sigma_ntil = Sigma_n(ind,ind);
    V_minustil = V_minus(r);
    V_plustil = V_plus(r);
    gammatil = gamma;
    CV_LF_bet_sigtil = CV_LF_bet_sig;
    R_cvtil = R_cv;
    Mtil = M;
    funl = @(null_meantil) myfunl(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil);
    CI_u(r) = fzero(funl,M);
    
    myfunu = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil) (Mtil-cvu_hyb_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil));
    Sigma_ntil = Sigma_n(ind,ind);
    V_minustil = V_minus(r);
    V_plustil = V_plus(r);
    gammatil = gamma;
    CV_LF_bet_sigtil = CV_LF_bet_sig;
    R_cvtil = R_cv;
    Mtil = M;
    funu = @(null_meantil) myfunu(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil);
    CI_l(r) = fzero(funu,M);
    
    %%%%Compuate equal-tailed conditional CI
    myfunl = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil) (Mtil-cvl_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil));
    Sigma_ntil = Sigma_n(ind,ind);
    V_minustil = V_minus(r);
    V_plustil = V_plus(r);
    leveltil = level;
    R_cvtil = R_cv;
    Mtil = M;
    funl = @(null_meantil) myfunl(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil);
    CI_u_cond(r) = fzero(funl,M);
    
    myfunu = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil) (Mtil-cvu_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil));
    Sigma_ntil = Sigma_n(ind,ind);
    V_minustil = V_minus(r);
    V_plustil = V_plus(r);
    leveltil = level;
    R_cvtil = R_cv;
    Mtil = M;
    funu = @(null_meantil) myfunu(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil);
    CI_l_cond(r) = fzero(funu,M);
    
    %%%%Compuate unbiased hybrid CI
    myfunlopt = @(null_meant,Sigma_nt,V_minust,V_plust,gammat,CV_LF_bet_sigt,R_cvt,Mt) (Mt-cvl_opt_hyb_fn(null_meant,Sigma_nt,V_minust,V_plust,gammat,CV_LF_bet_sigt,R_cvt,Mt));
    Sigma_nt = Sigma_n(ind,ind);
    V_minust = V_minus(r);
    V_plust = V_plus(r);
    gammat = gamma;
    CV_LF_bet_sigt = CV_LF_bet_sig;
    R_cvt = R_cv;
    Mt = M;
    funlopt = @(null_meant) myfunlopt(null_meant,Sigma_nt,V_minust,V_plust,gammat,CV_LF_bet_sigt,R_cvt,Mt);
    CI_u_opt(r) = fzero(funlopt,M);
    
    myfunuopt = @(null_meant,Sigma_nt,V_minust,V_plust,gammat,CV_LF_bet_sigt,R_cvt,Mt) (Mt-cvu_opt_hyb_fn(null_meant,Sigma_nt,V_minust,V_plust,gammat,CV_LF_bet_sigt,R_cvt,Mt));
    Sigma_nt = Sigma_n(ind,ind);
    V_minust = V_minus(r);
    V_plust = V_plus(r);
    gammat = gamma;
    CV_LF_bet_sigt = CV_LF_bet_sig;
    R_cvt = R_cv;
    Mt = M;
    funuopt = @(null_meant) myfunuopt(null_meant,Sigma_nt,V_minust,V_plust,gammat,CV_LF_bet_sigt,R_cvt,Mt);
    CI_l_opt(r) = fzero(funuopt,M);
    
    %%%%Compuate unbiased conditional CI
    myfunlopt = @(null_meant,Sigma_nt,V_minust,V_plust,levelt,R_cvt,Mt) (Mt-cvl_opt_fn(null_meant,Sigma_nt,V_minust,V_plust,levelt,R_cvt));
    Sigma_nt = Sigma_n(ind,ind);
    V_minust = V_minus(r);
    V_plust = V_plus(r);
    levelt = level;
    R_cvt = R_cv;
    Mt = M;
    funlopt = @(null_meant) myfunlopt(null_meant,Sigma_nt,V_minust,V_plust,levelt,R_cvt,Mt);
    CI_u_cond_opt(r) = fzero(funlopt,M);
    
    myfunuopt = @(null_meant,Sigma_nt,V_minust,V_plust,levelt,R_cvt,Mt) (Mt-cvu_opt_fn(null_meant,Sigma_nt,V_minust,V_plust,levelt,R_cvt));
    Sigma_nt = Sigma_n(ind,ind);
    V_minust = V_minus(r);
    V_plust = V_plus(r);
    levelt = level;
    R_cvt = R_cv;
    Mt = M;
    funuopt = @(null_meant) myfunuopt(null_meant,Sigma_nt,V_minust,V_plust,levelt,R_cvt,Mt);
    CI_l_cond_opt(r) = fzero(funuopt,M);
    %}
    %%%%Compuate naive/standard CI
    CI_l_naive(r) = M+norm_quant*sqrt(Sigma_n(ind,ind));
    CI_u_naive(r) = M-norm_quant*sqrt(Sigma_n(ind,ind));
    
    %Coverage calculations
    CI_LF_contain(r) = (CI_LF_l(r)<mean_vec(ind)).*(mean_vec(ind)<CI_LF_u(r));
    CI_contain_naive(r) = (CI_l_naive(r)<mean_vec(ind)).*(mean_vec(ind)<CI_u_naive(r));
    CI_contain(r) = (CI_l(r)<mean_vec(ind)).*(mean_vec(ind)<CI_u(r));
    CI_contain_opt(r) = (CI_l_opt(r)<mean_vec(ind)).*(mean_vec(ind)<CI_u_opt(r));
    CI_contain_cond(r) = (CI_l_cond(r)<mean_vec(ind)).*(mean_vec(ind)<CI_u_cond(r));
    CI_contain_cond_opt(r) = (CI_l_cond_opt(r)<mean_vec(ind)).*(mean_vec(ind)<CI_u_cond_opt(r));
    
    %%%%%%%%%%%%Compute conditional quantile-unbiased estimator
    myfunl = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil) (Mtil-cvl_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil));
    Sigma_ntil = Sigma_n(ind,ind);
    V_minustil = V_minus(r);
    V_plustil = V_plus(r);
    leveltil = 1;
    R_cvtil = R_cv;
    Mtil = M;
    funl = @(null_meantil) myfunl(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil);
    est_cond(r) = fzero(funl,M);
    
    %%%%%%%%%%%%Compute hybrid estimator
    myfunl_hyb = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil) (Mtil-cvl_hyb_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil));
    Sigma_ntil = Sigma_n(ind,ind);
    V_minustil = V_minus(r);
    V_plustil = V_plus(r);
    gammatil = 1;
    CV_LF_bet_sigtil = CV_LF_bet_sig;
    R_cvtil = R_cv;
    Mtil = M;
    funl_hyb = @(null_meantil) myfunl_hyb(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil);
    est_hyb(r) = fzero(funl_hyb,M);
    
    pseudo_true(r) = mean_vec(ind);
    
    %%%%%%%%%%%%Compute naive estimator
    est_naive(r) = M;
end;
%Compute length quantiles of different CIs
CI_naive_length = sort(CI_u_naive-CI_l_naive);
quants_CI_naive_length(:,j) = [CI_naive_length(round(0.05*R));CI_naive_length(round(0.25*R));CI_naive_length(round(0.5*R));CI_naive_length(round(0.75*R));CI_naive_length(round(0.95*R))];
CI_LF_length = sort(CI_LF_u-CI_LF_l);
quants_CI_LF_length(:,j) = [CI_LF_length(round(0.05*R));CI_LF_length(round(0.25*R));CI_LF_length(round(0.5*R));CI_LF_length(round(0.75*R));CI_LF_length(round(0.95*R))];
CI_length = sort(CI_u-CI_l);
quants_CI_length(:,j) = [CI_length(round(0.05*R));CI_length(round(0.25*R));CI_length(round(0.5*R));CI_length(round(0.75*R));CI_length(round(0.95*R))];
CI_length_opt = sort(CI_u_opt-CI_l_opt);
quants_CI_length_opt(:,j) = [CI_length_opt(round(0.05*R));CI_length_opt(round(0.25*R));CI_length_opt(round(0.5*R));CI_length_opt(round(0.75*R));CI_length_opt(round(0.95*R))];
CI_length_cond = sort(CI_u_cond-CI_l_cond);
quants_CI_length_cond(:,j) = [CI_length_cond(round(0.05*R));CI_length_cond(round(0.25*R));CI_length_cond(round(0.5*R));CI_length_cond(round(0.75*R));CI_length_cond(round(0.95*R))];
CI_length_cond_opt = sort(CI_u_cond_opt-CI_l_cond_opt);
quants_CI_length_cond_opt(:,j) = [CI_length_cond_opt(round(0.05*R));CI_length_cond_opt(round(0.25*R));CI_length_cond_opt(round(0.5*R));CI_length_cond_opt(round(0.75*R));CI_length_cond_opt(round(0.95*R))];

%Compute unconditional coverage probabilities of different CIs
CI_LF_cov_prob(j) = mean(CI_LF_contain);
CI_naive_cov_prob(j) = mean(CI_contain_naive);
CI_cov_prob(j) = mean(CI_contain);
CI_cov_prob_opt(j) = mean(CI_contain_opt);
CI_cov_prob_cond(j) = mean(CI_contain_cond);
CI_cov_prob_cond_opt(j) = mean(CI_contain_cond_opt);
%Compute coverage probabilities of different CIs, conditional on selecting
%true best
eff_reps_condl(j) = sum(ind_winner==ind_true);
CI_LF_cov_prob_condl(j) = sum((CI_LF_contain).*(ind_winner==ind_true))/sum(ind_winner==ind_true);
CI_naive_cov_prob_condl(j) = sum((CI_contain_naive).*(ind_winner==ind_true))/sum(ind_winner==ind_true);
CI_cov_prob_condl(j) = sum((CI_contain).*(ind_winner==ind_true))/sum(ind_winner==ind_true);
CI_cov_prob_opt_condl(j) = sum((CI_contain_opt).*(ind_winner==ind_true))/sum(ind_winner==ind_true);
CI_cov_prob_cond_condl(j) = sum((CI_contain_cond).*(ind_winner==ind_true))/sum(ind_winner==ind_true);
CI_cov_prob_cond_opt_condl(j) = sum((CI_contain_cond_opt).*(ind_winner==ind_true))/sum(ind_winner==ind_true);

%Compute absolute deviation quantiles for different estimators
AE = sort(abs((est_cond-pseudo_true)));
quants_AE(:,j) = [AE(round(0.05*R));AE(round(0.25*R));AE(round(0.5*R));AE(round(0.75*R));AE(round(0.95*R))];
AE_hyb = sort(abs((est_hyb-pseudo_true)));
quants_AE_hyb(:,j) = [AE_hyb(round(0.05*R));AE_hyb(round(0.25*R));AE_hyb(round(0.5*R));AE_hyb(round(0.75*R));AE_hyb(round(0.95*R))];
AE_naive = sort(abs((est_naive-pseudo_true)));
quants_AE_naive(:,j) = [AE_naive(round(0.05*R));AE_naive(round(0.25*R));AE_naive(round(0.5*R));AE_naive(round(0.75*R));AE_naive(round(0.95*R))];

%Compute two different median biasedness measures for different estimators
med_bias(j) = median((est_cond-pseudo_true));
med_bias_hyb(j) = median((est_hyb-pseudo_true));
med_bias_naive(j) = median((est_naive-pseudo_true));
exceed_prob_diff(j) = mean(est_cond>pseudo_true)-0.5;
exceed_prob_diff_hyb(j) = mean(est_hyb>pseudo_true)-0.5;
exceed_prob_diff_naive(j) = mean(est_naive>pseudo_true)-0.5;
end;


%{
%Compute ratios of length quantiles of different CIs relative to projection
%CI
length_ratio = quants_CI_length./quants_CI_LF_length;
%length_ratio_opt = quants_CI_length_opt./quants_CI_LF_length;
length_ratio_cond = quants_CI_length_cond./quants_CI_LF_length;
%length_ratio_cond_opt = quants_CI_length_cond_opt./quants_CI_LF_length;
%}

%Compute probabilities that lengths of different CIs exceed length of
%projection CI
%{
CI_LF_length = CI_LF_u-CI_LF_l;
CI_length = CI_u-CI_l;
prob_CI_length_exc = mean(CI_length>CI_LF_length);
CI_length_opt = CI_u_opt-CI_l_opt;
prob_CI_length_exc_opt = mean(CI_length_opt>CI_LF_length);
CI_length_cond = CI_u_cond-CI_l_cond;
prob_CI_length_exc_cond = mean(CI_length_cond>CI_LF_length);
CI_length_cond_opt = CI_u_cond_opt-CI_l_cond_opt;
prob_CI_length_exc_cond_opt = mean(CI_length_cond_opt>CI_LF_length);
%}


