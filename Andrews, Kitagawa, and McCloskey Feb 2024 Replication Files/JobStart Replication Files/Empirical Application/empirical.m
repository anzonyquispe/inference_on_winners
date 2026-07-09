clc
clear;
rng(1)

%%%%%%%%%%%%%%This code calculates the median unbiased estimator, the naive estimator, the
%%%%%%%%%%%%%%hybrid nearly unbiased estimator, the conditional CI, the projection CI, the
%%%%%%%%%%%%%%hybrid CI, the naive CI, the conditional FI and the hybrid FI for an
%%%%%%%%%%%%%%empirical application

load Sigma_js %%%%Input consistently-estimated covariance matrix
load mu_js %%%%%%%Input data vector
%Sigma_n = (1.84)^2*Sigma_n;
Sigma2 = (1315^2/Sigma_n(2,2))*Sigma_n;%(2607^2/Sigma_n(2,2))*Sigma_n;%(2607/Sigma_n(2,2))^2*Sigma_n;%(1315/Sigma_n(2,2))^2*Sigma_n;%(2607/1496)^2*Sigma_n;%(2607/1496)^2*Sigma_n;% %%%%%%%%%%Variance matrix for prediction

num_pol = size(Sigma_n,1); %number of policies
R_cv = 500000;%100000;%%10000; %number of replications used for cv computations
level = 0.05;%7*10^-3;% %nominal level of test
beta = level/10;%level of projection CI used in hybrid procedure
gamma = 1-(1-level)/(1-beta);%level of conditional hybrid CI
pd = makedist('Normal');
norm_quant = icdf(pd,level/2);

vars = diag(Sigma_n);
X = mu_n;
xi = mvnrnd(zeros(num_pol,1),Sigma_n,R_cv);
max_abs_t = max(abs(xi)./repmat(sqrt(vars)',R_cv,1),[],2);
sort_max_abs = sort(max_abs_t);
CV_LF_u = sort_max_abs(round(R_cv*(1-level)));
CV_LF_l = -CV_LF_u;
CV_LF_bet = sort_max_abs(round(R_cv*(1-beta)));

Z_minus = [];
Z_plus = [];
[M, ind] = max(X);
Z = X'-(Sigma_n(ind,:)/Sigma_n(ind,ind))*M;
for j=1:num_pol
    if Sigma_n(j,ind)<Sigma_n(ind,ind)
        Z_minus = [Z_minus,Sigma_n(ind,ind)*Z(j)/(Sigma_n(ind,ind)-Sigma_n(j,ind))];
    end
    if Sigma_n(j,ind)>Sigma_n(ind,ind)
        Z_plus = [Z_plus,Sigma_n(ind,ind)*Z(j)/(Sigma_n(ind,ind)-Sigma_n(j,ind))];
    end
end
if isempty(Z_minus)
    V_minus = -Inf;
else
    V_minus = max(Z_minus);
end
if isempty(Z_plus)
    V_plus = Inf;
else
    V_plus = min(Z_plus);
end

%%%%Compuate projection CI
CI_LF_u = M+sqrt(Sigma_n(ind,ind))*CV_LF_u;
CI_LF_l = M+sqrt(Sigma_n(ind,ind))*CV_LF_l;

CV_LF_bet_sig = sqrt(Sigma_n(ind,ind))*CV_LF_bet;

%%%%Compuate equal-tailed hybrid CI
myfunl = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil) (Mtil-cvl_hyb_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil));
Sigma_ntil = Sigma_n(ind,ind);
V_minustil = V_minus;
V_plustil = V_plus;
gammatil = gamma;
CV_LF_bet_sigtil = CV_LF_bet_sig;
R_cvtil = R_cv;
Mtil = M;
funl = @(null_meantil) myfunl(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil);
CI_u = fzero(funl,M);

myfunu = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil) (Mtil-cvu_hyb_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil));
Sigma_ntil = Sigma_n(ind,ind);
V_minustil = V_minus;
V_plustil = V_plus;
gammatil = gamma;
CV_LF_bet_sigtil = CV_LF_bet_sig;
R_cvtil = R_cv;
Mtil = M;
funu = @(null_meantil) myfunu(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil);
CI_l = fzero(funu,M);

%%%%Compuate equal-tailed conditional CI
myfunl = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil) (Mtil-cvl_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil));
Sigma_ntil = Sigma_n(ind,ind);
V_minustil = V_minus;
V_plustil = V_plus;
leveltil = level;
R_cvtil = R_cv;
Mtil = M;
funl = @(null_meantil) myfunl(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil);
CI_u_cond = fzero(funl,M);

myfunu = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil) (Mtil-cvu_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil));
Sigma_ntil = Sigma_n(ind,ind);
V_minustil = V_minus;
V_plustil = V_plus;
leveltil = level;
R_cvtil = R_cv;
Mtil = M;
funu = @(null_meantil) myfunu(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil);
CI_l_cond = fzero(funu,M);

%%%%Compuate conditional FI
myfunl = @(X2til,Mtil,null_meantil,Sigma12til,Xtil,Sigma_ntil,Sigma2til,theta_hattil,leveltil,R_cvtil) (Mtil-cvl_fn(null_meantil,Sigma12til,L12_fn(X2til,Xtil,Sigma_ntil,Sigma2til,theta_hattil),U12_fn(X2til,Xtil,Sigma_ntil,Sigma2til,theta_hattil),leveltil,R_cvtil)-X2til);
Mtil = M;
null_meantil = 0;
Sigma12til = Sigma_n(ind,ind)+Sigma2(ind,ind);
Xtil = X;
Sigma_ntil = Sigma_n;
Sigma2til = Sigma2;
theta_hattil = ind;
leveltil = level;
R_cvtil = R_cv;
funl = @(X2til) myfunl(X2til,Mtil,null_meantil,Sigma12til,Xtil,Sigma_ntil,Sigma2til,theta_hattil,leveltil,R_cvtil);
FI_u_cond = fzero(funl,M);

myfunu = @(X2til,Mtil,null_meantil,Sigma12til,Xtil,Sigma_ntil,Sigma2til,theta_hattil,leveltil,R_cvtil) (Mtil-cvu_fn(null_meantil,Sigma12til,L12_fn(X2til,Xtil,Sigma_ntil,Sigma2til,theta_hattil),U12_fn(X2til,Xtil,Sigma_ntil,Sigma2til,theta_hattil),leveltil,R_cvtil)-X2til);
Mtil = M;
null_meantil = 0;
Sigma12til = Sigma_n(ind,ind)+Sigma2(ind,ind);
Xtil = X;
Sigma_ntil = Sigma_n;
Sigma2til = Sigma2;
theta_hattil = ind;
leveltil = level;
R_cvtil = R_cv;
funu = @(X2til) myfunu(X2til,Mtil,null_meantil,Sigma12til,Xtil,Sigma_ntil,Sigma2til,theta_hattil,leveltil,R_cvtil);
FI_l_cond = fzero(funu,M);

%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%Compuate hybrid FI
myfunl = @(X2til,Mtil,null_meantil,Sigma12til,Xtil,Sigma_ntil,Sigma2til,theta_hattil,leveltil,R_cvtil) (Mtil-cvl_fn(null_meantil,Sigma12til,max(-sqrt(Sigma12til)*CV_LF_bet,L12_fn(X2til,Xtil,Sigma_ntil,Sigma2til,theta_hattil)),min(sqrt(Sigma12til)*CV_LF_bet,U12_fn(X2til,Xtil,Sigma_ntil,Sigma2til,theta_hattil)),leveltil,R_cvtil)-X2til);
Mtil = M;
null_meantil = 0;
Sigma12til = Sigma_n(ind,ind)+Sigma2(ind,ind);
Xtil = X;
Sigma_ntil = Sigma_n;
Sigma2til = Sigma2;
theta_hattil = ind;
leveltil = gamma;
R_cvtil = R_cv;
funl = @(X2til) myfunl(X2til,Mtil,null_meantil,Sigma12til,Xtil,Sigma_ntil,Sigma2til,theta_hattil,leveltil,R_cvtil);
FI_u_hyb = fzero(funl,M);

myfunu = @(X2til,Mtil,null_meantil,Sigma12til,Xtil,Sigma_ntil,Sigma2til,theta_hattil,leveltil,R_cvtil) (Mtil-cvu_fn(null_meantil,Sigma12til,max(-sqrt(Sigma12til)*CV_LF_bet,L12_fn(X2til,Xtil,Sigma_ntil,Sigma2til,theta_hattil)),min(sqrt(Sigma12til)*CV_LF_bet,U12_fn(X2til,Xtil,Sigma_ntil,Sigma2til,theta_hattil)),leveltil,R_cvtil)-X2til);
Mtil = M;
null_meantil = 0;
Sigma12til = Sigma_n(ind,ind)+Sigma2(ind,ind);
Xtil = X;
Sigma_ntil = Sigma_n;
Sigma2til = Sigma2;
theta_hattil = ind;
leveltil = gamma;
R_cvtil = R_cv;
funu = @(X2til) myfunu(X2til,Mtil,null_meantil,Sigma12til,Xtil,Sigma_ntil,Sigma2til,theta_hattil,leveltil,R_cvtil);
FI_l_hyb = fzero(funu,M);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%Compuate naive/standard CI
CI_l_naive = M+norm_quant*sqrt(Sigma_n(ind,ind));
CI_u_naive = M-norm_quant*sqrt(Sigma_n(ind,ind));

%%%%%%%%%%%%Compute conditional quantile-unbiased estimator
myfunl = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil) (Mtil-cvl_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil));
Sigma_ntil = Sigma_n(ind,ind);
V_minustil = V_minus;
V_plustil = V_plus;
leveltil = 1;
R_cvtil = R_cv;
Mtil = M;
funl = @(null_meantil) myfunl(null_meantil,Sigma_ntil,V_minustil,V_plustil,leveltil,R_cvtil,Mtil);
est_cond = fzero(funl,M);

%%%%%%%%%%%%Compute hybrid estimator
myfunl_hyb = @(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil) (Mtil-cvl_hyb_fn(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil));
Sigma_ntil = Sigma_n(ind,ind);
V_minustil = V_minus;
V_plustil = V_plus;
gammatil = 1;
CV_LF_bet_sigtil = CV_LF_bet_sig;
R_cvtil = R_cv;
Mtil = M;
funl_hyb = @(null_meantil) myfunl_hyb(null_meantil,Sigma_ntil,V_minustil,V_plustil,gammatil,CV_LF_bet_sigtil,R_cvtil,Mtil);
est_hyb = fzero(funl_hyb,M);

%%%%%%%%%%%%Compute naive estimator
est_naive = M;
    
    
    
    

