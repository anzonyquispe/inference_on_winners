clear

load quants_true_abs_diff_full
load quants_true_abs_diff_SS
load scaling

close all

plot(scaling,quants_true_abs_diff_SS(3,:),'-xk',scaling,quants_true_abs_diff_full(3,:),'-sk','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
%ylim([800,2900])
xlabel('Scaling','FontSize',16)
ylabel('Median Absolue Treatment Effect Loss','FontSize',16)
legend('Split-Sample','Full Sample')

