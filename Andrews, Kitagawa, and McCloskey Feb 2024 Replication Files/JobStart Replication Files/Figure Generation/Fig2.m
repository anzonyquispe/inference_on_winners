clear

load quants_CI_length
load quants_CI_length_cond
load quants_CI_LF_length
load quants_CI_naive_length
load scaling

close all

plot(scaling,quants_CI_naive_length(3,:),'-xk',scaling,quants_CI_LF_length(3,:),'-ok',scaling,quants_CI_length_cond(3,:),'-^k',scaling,quants_CI_length(3,:),'-sk','LineWidth',2,'MarkerSize',8)
%ax=gca;ax.FontSize=16;
xline(0.513)
xlim([-0.1,2.6])
xlabel('Scaling','FontSize',16)
ylabel('Median Length','FontSize',16)
legend('Conventional','Projection','Conditional','Hybrid')

