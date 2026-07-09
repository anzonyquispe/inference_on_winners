function [] = Split_hist_plots(num_CZs,R_cv,level,beta,weighting,num_draws,tau)

%% Load the relevant workspace
try
  load(sprintf('Data/Saved Workspaces/Split_hist_simulations_numCZs%gR%glevel%gbeta%gweighting%gnum_draws%gtau%g.mat',num_CZs,R_cv,level,beta,weighting,num_draws,tau))
catch
  disp('You first need to do the simulations for this set of parameters.')
end

%% Combined plot
close all
figure(1)

subplot(3,2,1)
%Plot average gains from selecting top third of tracts using naive
%naive_selection_gains=(Naivetarget-city_mean)*scaling;
naive_selection_gains=Naivetarget*scaling;
histogram(naive_selection_gains,'FaceColor',[0.2 0.2 0.2])
ax=gca;ax.FontSize=16;
xlabel('Gains from Selected Tracts','FontSize',16)
ylabel('CZ Count','FontSize',16)
title('(a)')


subplot(3,2,2)
%Plot tract-level standard deviation of mobility under this simulation
%design
histogram(mobility_SD,'FaceColor',[0.2 0.2 0.2])
ax=gca;ax.FontSize=16;
xlabel('Standard Deviation of Mobility','FontSize',16)
ylabel('CZ Count','FontSize',16)
title('(b)')


% subplot(3,2,2) 
% %This subplot is now only used to display the legend, instead of comparing
% %the bias of different estimators, but useful to keep this way because we
% %need the exact colors for the other histograms.
% cond_bias_scaled=Med_bias*scaling;
% histogram(Naive_bias_scaled,'BinEdges',[-0.015:.0025:0.025],'FaceColor',[0.4660 0.6740 0.1880])
% hold on
% histogram(cond_bias_scaled,'FaceColor',[0.6 0.6 0.6])
% ax=gca; ax.FontSize=16;
% ax.Position=[0.8 0.9 0.0001 0.0001];
% hold off
% xlabel('Median Bias','FontSize',1)
% legend('Conventional SS','Alternative SS','Location','North')
% ylabel('CZ Count','FontSize',1)


subplot(3,2,3)
%Compare bias of different estimators
Naive_bias_scaled=Naive_bias*scaling;
cond_bias_scaled=Med_bias*scaling;
% hyb_bias_scaled=Hyb_bias*scaling;
histogram(Naive_bias_scaled,'BinEdges',[-0.01:.0005:0.01],'FaceColor',[0.4660 0.6740 0.1880])
hold on
% histogram(Shrunk_bias_scaled,'BinEdges',[-0.0125:.0025:0.0225],'FaceColor',[0.6350 0.0780 0.1840])
histogram(cond_bias_scaled,'FaceColor',[0.6 0.6 0.6])
% histogram(hyb_bias_scaled,'FaceColor',[0 0.4470 0.7410])
ax=gca; ax.FontSize=16;
hold off
xlabel('Median Bias')
ylabel('CZ Count','FontSize',16)
title('(c)')

subplot(3,2,4)
%Compare median AE of different estimators
% hyb_AE_scaled=Hyb_AE*scaling;
% Shrunk_AE_scaled=Shrinkage_AE*scaling;
Naive_AE_scaled=Naive_AE*scaling;
cond_AE_scaled=Med_AE*scaling;
histogram(Naive_AE_scaled,'FaceColor',[0.4660 0.6740 0.1880])
hold on
% histogram(Shrunk_AE_scaled,'FaceColor',[0.6350 0.0780 0.1840])
histogram(cond_AE_scaled,'FaceColor',[0.6 0.6 0.6])
% histogram(hyb_AE_scaled,'FaceColor',[0 0.4470 0.7410])
ax=gca; ax.FontSize=16;
xlim([0,0.01])
hold off
xlabel('Median Absolute Error')
ylabel('CZ Count','FontSize',16)
title('(d)')

subplot(3,2,5)
%Compare coverage of different estimators
cond_cov_scaled=ET_coverage;
% hyb_cov_scaled=Hyb_coverage;
% Shrunk_cov_scaled=Shrinkage_coverage;
Naive_cov_scaled=Naive_coverage;
% Proj_cov_scaled=Proj_coverage;
histogram(Naive_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0.4660 0.6740 0.1880])
hold on
% histogram(Shrunk_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0.6350 0.0780 0.1840])
histogram(cond_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0.6 0.6 0.6])
% histogram(hyb_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0 0.4470 0.7410])
% histogram(Proj_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0.7410 0.4470 0])
ax=gca; ax.FontSize=16;
xlim([0,1])
hold off
xlabel('Coverage')
ylabel('CZ Count','FontSize',16)
title('(e)')

subplot(3,2,6)
%Compare median length of different estimators
cond_length_scaled=ET_Med_length*scaling;
% hyb_length_scaled=Hyb_Med_length*scaling;
% Shrunk_length_scaled=Shrinkage_Med_length*scaling;
Naive_length_scaled=Naive_Med_length*scaling;
% Proj_length_scaled=Proj_Med_length*scaling;
histogram(Naive_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0.4660 0.6740 0.1880])
hold on
% histogram(Shrunk_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0.6350 0.0780 0.1840])
histogram(cond_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0.6 0.6 0.6])
% histogram(hyb_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0 0.4470 0.7410])
% histogram(Proj_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0.7410 0.4470 0])
ax=gca; ax.FontSize=16;
xlim([0,0.03])
hold off
xlabel('Median Length')
ylabel('CZ Count','FontSize',16)
legend('Conventional SS','Alternative SS','Location','NE')
title('(f)')

titleprelim = sprintf('Figures/Split hist plots/Split_hist_plot_numCZs%gR%glevel%gbeta%gweighting%gnum_draws%gtau%g',num_CZs,R_cv,level,beta,weighting,num_draws,tau);
titleprelim = strrep(titleprelim,'.','p');
%titlefig = append(titleprelim,'.fig');
titlepdf = append(titleprelim,'.pdf');
titleeps = append(titleprelim,'.eps');


set(gcf,'PaperUnits','inches','PaperPosition',[0 0 20 16])

%saveas(gcf,titlefig);
%print(titlepdf,'-dpdf','-fillpage');
print(titleeps,'-depsc');

end