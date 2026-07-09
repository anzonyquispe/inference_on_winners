function [F] = F_SS_A(y,xi1,l,u,mu,var,c)

% num = mean(normcdf((y-xi1-c*mu)./sqrt(c*var)).*((xi1 >= l) .* (xi1 <= u)));
% den = sqrt(var)*normcdf((u-mu)/sqrt(var)) - normcdf((l-mu)/sqrt(var)) ;
% if den ~= 0
%     F = den/num;
% else
%     F=1;
% end

num = normcdf((y-xi1-c*mu)./sqrt(c*var));
num_yes = logical((xi1 >= l) .* (xi1 <= u));
num_no = ~num_yes;
num(num_no)=0;

num = mean(num);
den = normcdf((u-mu)/sqrt(var)) - normcdf((l-mu)/sqrt(var)) ;

if den ~= 0
    F=num/den;
else
    F=1;%num;
end

% l=V_lo1;
% u=V_up1;
% y=Y_star;
% mu=naive_estimate1;
% var=naive_se1^2;
% 
% 
% grid = linspace(l,10,R_cv);
% grid_prob = normpdf(grid,xi1_mu,xi1_var);
% grid_val = normcdf((y-grid-c*mu)./sqrt(c*var));
% 
% num = sum(grid_prob.*grid_val);
% den = normcdf((u-mu)/sqrt(var)) - normcdf((l-mu)/sqrt(var));
% 
% F=num/den;


end

