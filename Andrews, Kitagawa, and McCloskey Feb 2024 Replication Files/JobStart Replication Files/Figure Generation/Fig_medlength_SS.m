clear

load quants_CI_SS_length
load quants_CI_SS_cond_length
load scaling

close all

plot(scaling,quants_CI_SS_length(3,:),'-xk',scaling,quants_CI_SS_cond_length(3,:),'-sk','LineWidth',2,'MarkerSize',8)
%ax=gca;ax.FontSize=16;
xline(0.513)
xlim([-0.1,2.6])
xlabel('Scaling','FontSize',16)
ylabel('Median Length','FontSize',16)
legend('Conventional','Alternative')

