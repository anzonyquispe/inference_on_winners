function trunc_cdf_diff = trunc_cdf_diff_alt_fn(x,null_mean,var,c,bounds,level,R_cv)

%%%%%%%%%%%%%This function computes the quantile of a mixed (non-)truncated
%%%%%%%%%%%%%normal distribution truncated to an independent conditioning set
X = trandn(((bounds(1)-null_mean)/sqrt(var))*ones(R_cv,1),((bounds(2)-null_mean)/sqrt(var))*ones(R_cv,1));
trunc = null_mean+sqrt(var)*X;
cond_exp = mean(normcdf((x-trunc-c*null_mean)/sqrt(c*var)));

Phi_u = normcdf((bounds(2)-null_mean)/sqrt(var));
Phi_l = normcdf((bounds(1)-null_mean)/sqrt(var));
%num_cdf = cond_exp*(Phi_u-Phi_l);
%den_cdf = Phi_u-Phi_l;
%trunc_cdf_diff = num_cdf-level*den_cdf;
trunc_cdf_diff=cond_exp-level;%IA: revised this to avoid a numerical *0 issue we were running into with the other version
