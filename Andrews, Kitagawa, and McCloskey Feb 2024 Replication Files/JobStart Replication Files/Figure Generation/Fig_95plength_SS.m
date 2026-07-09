clear

load quants_CI_SS_length
load quants_CI_SS_cond_length
load scaling

close all

plot(scaling,quants_CI_SS_length(5,:),'-xk',scaling,quants_CI_SS_cond_length(5,:),'-sk','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
ylim([4000,22000])
xlabel('Scaling','FontSize',16)
ylabel('95^{th} Percentile Length','FontSize',16)
legend('Conventional','Alternative')

