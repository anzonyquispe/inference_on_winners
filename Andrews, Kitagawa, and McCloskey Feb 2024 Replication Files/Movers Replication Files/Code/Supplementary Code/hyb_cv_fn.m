function cv_l = hyb_cv_fn(null_mean,var,V_minus,V_plus,gamma,CV_LF_bet_sig,R_cv,M)
%This function computes the lower quantile of a truncated
%normal distribution truncated to a hybrid conditioning set

    V_til_minus = max(V_minus,null_mean-CV_LF_bet_sig);
    V_til_plus = min(V_plus,null_mean+CV_LF_bet_sig);
    X = real(trandn(((V_til_minus-null_mean)./sqrt(var))*ones(1,R_cv),((V_til_plus-null_mean)./sqrt(var))*ones(1,R_cv)));
    trunc = null_mean+sqrt(var).*X;
    sorted = sort(trunc');
    mainIndexSet = V_minus<=null_mean+CV_LF_bet_sig & V_plus>=null_mean-CV_LF_bet_sig & null_mean>=M-CV_LF_bet_sig & null_mean<=M+CV_LF_bet_sig;
    cv_l = 10000000000 * ones(size(mainIndexSet));
    values = sorted(round(R_cv*gamma), : )';
    cv_l(mainIndexSet) = values(mainIndexSet);
    cv_l(null_mean<M-CV_LF_bet_sig) = -10000000000;
    cv_l = values;
    
end