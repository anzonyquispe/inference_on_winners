function trunc_cdf_diff = trunc_cdf_diff_alt_fn(x,null_mean,var,c,bounds,level,R_cv)

%%%%%%%%%%%%%This function computes the quantile of a mixed (non-)truncated
%%%%%%%%%%%%%normal distribution truncated to an independent conditioning set
cond_exp = zeros(size(bounds,1),1);
for j=1:size(bounds,1)
    X = trandn(((bounds(j,1)-null_mean)/sqrt(var))*ones(R_cv,1),((bounds(j,2)-null_mean)/sqrt(var))*ones(R_cv,1));
    trunc = null_mean+sqrt(var)*X;
    cond_exp(j) = mean(normcdf((x-trunc-c*null_mean)/sqrt(c*var)));
end
Phi_u = normcdf((bounds(:,2)-null_mean)/sqrt(var));
Phi_l = normcdf((bounds(:,1)-null_mean)/sqrt(var));
num_cdf = sum(cond_exp.*(Phi_u-Phi_l));
den_cdf = sum(Phi_u-Phi_l);
trunc_cdf_diff = num_cdf-level*den_cdf;

