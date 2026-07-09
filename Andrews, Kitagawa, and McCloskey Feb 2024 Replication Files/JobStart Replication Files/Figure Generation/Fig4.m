clear

load quants_AE_naive
load quants_AE_hyb
load quants_AE
load scaling

close all

plot(scaling,quants_AE_naive(3,:),'-xk',scaling,quants_AE(3,:),'-^k',scaling,quants_AE_hyb(3,:),'-sk','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
ylim([800,2900])
xlabel('Scaling','FontSize',16)
ylabel('Median Absolue Error','FontSize',16)
legend('Conventional','Conditional Median Unbiased','Hybrid')

