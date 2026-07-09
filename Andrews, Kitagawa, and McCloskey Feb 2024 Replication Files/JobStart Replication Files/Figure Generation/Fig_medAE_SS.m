clear

load quants_AE_SS
load quants_AE_SS_cond
load scaling

close all

plot(scaling,quants_AE_SS(3,:),'-xk',scaling,quants_AE_SS_cond(3,:),'-sk','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
%ylim([800,2900])
xlabel('Scaling','FontSize',16)
ylabel('Median Absolue Error','FontSize',16)
legend('Conventional','Alternative')

