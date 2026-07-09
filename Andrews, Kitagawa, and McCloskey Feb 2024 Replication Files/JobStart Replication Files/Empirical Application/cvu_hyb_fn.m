function cv_u = cvu_hyb_fn(null_mean,var,V_minus,V_plus,gamma,CV_LF_bet_sig,R_cv,M)

%%%%%%%%%%%%%This function computes the upper quantile of a truncated
%%%%%%%%%%%%%normal distribution truncated to a hybrid conditioning set

if V_minus<=null_mean+CV_LF_bet_sig && V_plus>=null_mean-CV_LF_bet_sig && null_mean>=M-CV_LF_bet_sig && null_mean<=M+CV_LF_bet_sig
    V_til_minus = max(V_minus,null_mean-CV_LF_bet_sig);
    V_til_plus = min(V_plus,null_mean+CV_LF_bet_sig);
    X = trandn(((V_til_minus-null_mean)/sqrt(var))*ones(R_cv,1),((V_til_plus-null_mean)/sqrt(var))*ones(R_cv,1));
    trunc = null_mean+sqrt(var)*X;
    sorted = sort(trunc);
    cv_u = sorted(round(R_cv*(1-gamma/2)));
elseif null_mean<M-CV_LF_bet_sig
    cv_u = -10000000000;
elseif null_mean>M+CV_LF_bet_sig
    cv_u = 10000000000;
else 
    cv_u = 10000000000;
end
