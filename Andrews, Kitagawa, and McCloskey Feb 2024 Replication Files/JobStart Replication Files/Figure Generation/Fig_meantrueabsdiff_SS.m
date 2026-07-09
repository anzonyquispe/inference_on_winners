clear

load mean_true_abs_diff_full
load mean_true_abs_diff_SS
load scaling

close all

plot(scaling,mean_true_abs_diff_SS,'-xk',scaling,mean_true_abs_diff_full,'-sk','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
%ylim([800,2900])
xlabel('Scaling','FontSize',16)
ylabel('Average Regret','FontSize',16)
legend('Split-Sample','Full Sample')

