clear

load CI_naive_cov_prob 
load exceed_prob_diff_naive 
load med_bias_naive
load scaling

close all

subplot(3,1,1)
plot(scaling,CI_naive_cov_prob,'-xk','LineWidth',2,'MarkerSize',8)
%ax=gca;ax.FontSize=16;
xline(0.513)
xlim([-0.1,2.6])
ylim([0.7,1])
xlabel('Scaling')
ylabel('Coverage Probability')
title('Unconditional Coverage Probability of Conventional 95% CIs')

subplot(3,1,2)
plot(scaling,exceed_prob_diff_naive,'-xk','LineWidth',2,'MarkerSize',8)
%ax=gca;ax.FontSize=16;
xline(0.513)
xlim([-0.1,2.6])
ylim([-0.1,0.55])
xlabel('Scaling')
ylabel('Probability')
title('Over-Estimation Probability Minus 1/2 of Conventional Estimator')

subplot(3,1,3)
plot(scaling,med_bias_naive,'-xk','LineWidth',2,'MarkerSize',8)
%ax=gca;ax.FontSize=16;
xline(0.513)
xlim([-0.1,2.6])
ylim([-100,2900])
xlabel('Scaling')
ylabel('Median Bias')
title('Median Bias of Conventional Estimator')

