function cv_u = cvu_fn(null_mean,var,V_minus,V_plus,level,R_cv)

%%%%%%%%%%%%%This function computes the upper quantile of a truncated
%%%%%%%%%%%%%normal distribution truncated to a independent conditioning set

X = trandn(((V_minus-null_mean)/sqrt(var))*ones(R_cv,1),((V_plus-null_mean)/sqrt(var))*ones(R_cv,1));
trunc = null_mean+sqrt(var)*X;
sorted = sort(trunc);
cv_u = sorted(round(R_cv*(1-level/2)));