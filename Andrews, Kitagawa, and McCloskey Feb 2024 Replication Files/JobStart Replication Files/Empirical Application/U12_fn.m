function V_plus = U12_fn(X2,X1,Sigma1,Sigma2,theta_hat)

%%%%%%%%%%%%%This function computes the upper truncation bound used in the
%%%%%%%%%%%%%computation of a conditional forecast interval

Sigma12 = Sigma1+Sigma2;

Z_plus = [];
Z = X1'-(Sigma1(theta_hat,:)/Sigma12(theta_hat,theta_hat))*(X1(theta_hat)-X2);
for j=1:length(X1)
    if Sigma1(j,theta_hat)>Sigma1(theta_hat,theta_hat)
        Z_plus = [Z_plus,Sigma12(theta_hat,theta_hat)*(Z(j)-Z(theta_hat))/(Sigma1(theta_hat,theta_hat)-Sigma1(j,theta_hat))];
    end
end
if isempty(Z_plus)
    V_plus = Inf;
else
    V_plus = min(Z_plus);
end