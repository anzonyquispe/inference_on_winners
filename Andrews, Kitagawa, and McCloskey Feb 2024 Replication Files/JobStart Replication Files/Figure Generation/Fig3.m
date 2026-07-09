clear

load quants_CI_length
load quants_CI_length_cond
load quants_CI_LF_length
load quants_CI_naive_length
load scaling

close all

plot(scaling,quants_CI_naive_length(5,:),'-xk',scaling,quants_CI_LF_length(5,:),'-ok',scaling,quants_CI_length_cond(5,:),'-^k',scaling,quants_CI_length(5,:),'-sk','LineWidth',2,'MarkerSize',8)
%ax=gca;ax.FontSize=16;
xline(0.513)
xlim([-0.1,2.6])
ylim([4000,22000])
xlabel('Scaling','FontSize',16)
ylabel('95^{th} Percentile Length','FontSize',16)
legend('Conventional','Projection','Conditional','Hybrid')

