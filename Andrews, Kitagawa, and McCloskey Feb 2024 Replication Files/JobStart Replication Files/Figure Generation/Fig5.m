clear

load CI_naive_cov_prob_condl
load CI_LF_cov_prob_condl
load CI_cov_prob_cond_condl
load CI_cov_prob_condl
load scaling_alt

close all

plot(scaling_alt,CI_naive_cov_prob_condl,'-xk',scaling_alt,CI_LF_cov_prob_condl,'-ok',scaling_alt,CI_cov_prob_cond_condl,'-^k',scaling_alt,CI_cov_prob_condl,'-sk','LineWidth',2,'MarkerSize',8)
%ax=gca;ax.FontSize=16;
xline(0.513)
xlim([-0.6,2.6])
ylim([-0.05,1.05])
xlabel('Scaling','FontSize',16)
ylabel('Conditional Coverage Probability','FontSize',16)
legend('Conventional','Projection','Conditional','Hybrid','Location','SouthEast')

