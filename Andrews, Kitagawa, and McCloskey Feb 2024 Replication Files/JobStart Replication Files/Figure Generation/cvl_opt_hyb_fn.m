function cv_l = cvl_opt_hyb_fn(null_mean,var,V_minus,V_plus,gamma,CV_LF_bet_sig,R_cv,M)

%%%%%%%%%%%%%This function computes the lower quantile corresponding to an unbiased test of a truncated
%%%%%%%%%%%%%normal distribution truncated to a hybrid conditioning set

if V_minus<=null_mean+CV_LF_bet_sig && V_plus>=null_mean-CV_LF_bet_sig && null_mean>=M-CV_LF_bet_sig && null_mean<=M+CV_LF_bet_sig
    V_til_minus = max(V_minus,null_mean-CV_LF_bet_sig);
    V_til_plus = min(V_plus,null_mean+CV_LF_bet_sig);
    X = trandn(((V_til_minus-null_mean)/sqrt(var))*ones(R_cv,1),((V_til_plus-null_mean)/sqrt(var))*ones(R_cv,1));
    trunc = null_mean+sqrt(var)*X;
    sorted = sort(trunc);
    grid_size = floor(gamma*R_cv);
    quants = zeros(grid_size,2);
    for i=1:grid_size
        quants(i,1) = sorted(i);
        quants(i,2) = sorted(floor(R_cv*(1-gamma))+i);
    end;
    [~,argmintil] = min(abs((normpdf((quants(:,1)-null_mean)/sqrt(var))-normpdf((quants(:,2)-null_mean)/sqrt(var)))./(normcdf((quants(:,2)-null_mean)/sqrt(var))-normcdf((quants(:,1)-null_mean)/sqrt(var)))-(normpdf((V_minus-null_mean)/sqrt(var))-normpdf((V_plus-null_mean)/sqrt(var)))./(normcdf((V_plus-null_mean)/sqrt(var))-normcdf((V_minus-null_mean)/sqrt(var)))));
    cv_l = quants(argmintil,1);
elseif null_mean<M-CV_LF_bet_sig
    cv_l = -10000000000;
elseif null_mean>M+CV_LF_bet_sig
    cv_l = 10000000000;
else 
    cv_l = 10000000000;
end