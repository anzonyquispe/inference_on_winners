clear

load quants_AE_naive
load quants_AE_hyb
load quants_AE
load scaling

close all

subplot(2,2,1)
plot(scaling,quants_AE_naive(1,:),'-y',scaling,quants_AE_naive(2,:),'-b',scaling,quants_AE_naive(3,:),'-k',scaling,quants_AE_naive(4,:),'-g',scaling,quants_AE_naive(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
%ylim([7000,14000])
xlabel('Scaling')
ylabel('Absolute Error')
title('Conventional Estimator')

subplot(2,2,2)
plot(scaling,quants_AE_naive(1,:),'-y',scaling,quants_AE_naive(2,:),'-b',scaling,quants_AE_naive(3,:),'-k',scaling,quants_AE_naive(4,:),'-g',scaling,quants_AE_naive(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
ylim([7000,14000])
ax=gca; ax.FontSize=16;
ax.Position=[0.8 0.9 0.0001 0.0001];
xlabel('Scaling')
ylabel('Absolute Error')
legend('5^{th} Quantile','25^{th} Quantile','Median','75^{th} Quantile','95^{th} Quantile','FontSize',10)

subplot(2,2,3)
plot(scaling,quants_AE(1,:),'-y',scaling,quants_AE(2,:),'-b',scaling,quants_AE(3,:),'-k',scaling,quants_AE(4,:),'-g',scaling,quants_AE(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
xlabel('Scaling')
ylabel('Absolute Error')
title('Cond. Med. Unb. Estimator')

subplot(2,2,4)
plot(scaling,quants_AE_hyb(1,:),'-y',scaling,quants_AE_hyb(2,:),'-b',scaling,quants_AE_hyb(3,:),'-k',scaling,quants_AE_hyb(4,:),'-g',scaling,quants_AE_hyb(5,:),'-r','LineWidth',2,'MarkerSize',8)
xline(0.513)
xlim([-0.1,2.6])
xlabel('Scaling')
ylabel('Absolute Error')
title('Hybrid Estimator')




