function cv_l = cvl_opt_fn(null_mean,var,V_minus,V_plus,level,R_cv)

%%%%%%%%%%%%%This function computes the lower quantile corresponding to an unbiased test of a truncated
%%%%%%%%%%%%%normal distribution

X = trandn(((V_minus-null_mean)/sqrt(var))*ones(R_cv,1),((V_plus-null_mean)/sqrt(var))*ones(R_cv,1));
trunc = null_mean+sqrt(var)*X;
sorted = sort(trunc);
grid_size = floor(level*R_cv);
quants = zeros(grid_size,2);
for i=1:grid_size
    quants(i,1) = sorted(i);
    quants(i,2) = sorted(floor(R_cv*(1-level))+i);
end;


[mintil,argmintil] = min(abs((normpdf((quants(:,1)-null_mean)/sqrt(var))-normpdf((quants(:,2)-null_mean)/sqrt(var)))./(normcdf((quants(:,2)-null_mean)/sqrt(var))-normcdf((quants(:,1)-null_mean)/sqrt(var)))-(normpdf((V_minus-null_mean)/sqrt(var))-normpdf((V_plus-null_mean)/sqrt(var)))./(normcdf((V_plus-null_mean)/sqrt(var))-normcdf((V_minus-null_mean)/sqrt(var)))));
cv_l = quants(argmintil,1);