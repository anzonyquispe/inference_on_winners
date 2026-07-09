clear

load quants_CI_length
load quants_CI_length_opt
load quants_CI_length_cond
load quants_CI_length_cond_opt
load quants_CI_LF_length
load scaling

close all

subplot(3,2,1)
plot(scaling,quants_CI_LF_length(1,:),'-y',scaling,quants_CI_LF_length(2,:),'-b',scaling,quants_CI_LF_length(3,:),'-k',scaling,quants_CI_LF_length(4,:),'-g',scaling,quants_CI_LF_length(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
ylim([7000,14000])
xlabel('Scaling')
ylabel('Length')
title('Projection CIs')

subplot(3,2,2)
plot(scaling,quants_CI_LF_length(1,:),'-y',scaling,quants_CI_LF_length(2,:),'-b',scaling,quants_CI_LF_length(3,:),'-k',scaling,quants_CI_LF_length(4,:),'-g',scaling,quants_CI_LF_length(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
ylim([7000,14000])
ax=gca; ax.FontSize=16;
ax.Position=[0.8 0.9 0.0001 0.0001];
xlabel('Scaling')
ylabel('Length')
legend('5^{th} Quantile','25^{th} Quantile','Median','75^{th} Quantile','95^{th} Quantile','FontSize',10)

subplot(3,2,3)
plot(scaling,quants_CI_length_cond(1,:),'-y',scaling,quants_CI_length_cond(2,:),'-b',scaling,quants_CI_length_cond(3,:),'-k',scaling,quants_CI_length_cond(4,:),'-g',scaling,quants_CI_length_cond(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
xlabel('Scaling')
ylabel('Length')
title('Equal-Tailed Conditional CIs')

subplot(3,2,4)
plot(scaling,quants_CI_length_cond_opt(1,:),'-y',scaling,quants_CI_length_cond_opt(2,:),'-b',scaling,quants_CI_length_cond_opt(3,:),'-k',scaling,quants_CI_length_cond_opt(4,:),'-g',scaling,quants_CI_length_cond_opt(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
xlabel('Scaling')
ylabel('Length')
title('UMAU Conditional CIs')

subplot(3,2,5)
plot(scaling,quants_CI_length(1,:),'-y',scaling,quants_CI_length(2,:),'-b',scaling,quants_CI_length(3,:),'-k',scaling,quants_CI_length(4,:),'-g',scaling,quants_CI_length(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
ylim([4000,14000])
xlabel('Scaling')
ylabel('Length')
title('Hybrid Equal-Tailed CIs')

subplot(3,2,6)
plot(scaling,quants_CI_length_opt(1,:),'-y',scaling,quants_CI_length_opt(2,:),'-b',scaling,quants_CI_length_opt(3,:),'-k',scaling,quants_CI_length_opt(4,:),'-g',scaling,quants_CI_length_opt(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
ylim([4000,14000])
xlabel('Scaling')
ylabel('Length')
title('Hybrid UMAU CIs')




