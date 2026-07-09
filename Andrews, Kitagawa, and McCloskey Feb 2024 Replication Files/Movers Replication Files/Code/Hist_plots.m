function [] = Hist_plots(num_CZs,R_cv,level,beta,weighting,num_draws)

%% Load the relevant workspace
try
  load(sprintf('Data/Saved Workspaces/Hist_simulations_numCZs%gR%glevel%gbeta%gweighting%gnum_draws%g.mat',num_CZs,R_cv,level,beta,weighting,num_draws))
catch
  disp('You first need to do the simulations for this set of parameters.')
end

%% Combined plot
close all
f=figure(1)

subplot(3,2,1)
%Plot average gains from selecting top third of tracts using naive
%naive_selection_gains=(Naivetarget-city_mean)*scaling;
naive_selection_gains=Naivetarget*scaling;
histogram(naive_selection_gains,'FaceColor',[0.2 0.2 0.2])
ax=gca;ax.FontSize=16;
xlabel('Gains from Selected Tracts','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(a)','FontSize',24)

subplot(3,2,2)
%Plot tract-level standard deviation of mobility under this simulation
%design
histogram(mobility_SD*scaling,'FaceColor',[0.2 0.2 0.2])
ax=gca;ax.FontSize=16;
xlabel('Standard Deviation of Mobility','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(b)','FontSize',24)

%subplot(3,2,2) 
% %This subplot is now only used to display the legend, instead of comparing
% %the bias of different estimators, but useful to keep this way because we
% %need the exact colors for the other histograms.
% Naive_bias_scaled=Naive_bias*scaling;
% Shrunk_bias_scaled=Shrinkage_bias*scaling;
% cond_bias_scaled=Med_bias*scaling;
% hyb_bias_scaled=Hyb_bias*scaling;
% histogram(Naive_bias_scaled,'BinEdges',[-0.015:.0025:0.025],'FaceColor',[0.4660 0.6740 0.1880])
% hold on
% histogram(Shrunk_bias_scaled,'BinEdges',[-0.015:.0025:0.025],'FaceColor',[0.6350 0.0780 0.1840])
% histogram(cond_bias_scaled,'FaceColor',[0.6 0.6 0.6])
% histogram(hyb_bias_scaled,'FaceColor',[0 0.4470 0.7410])
% histogram(hyb_bias_scaled-0.01,'FaceColor',[0.7410 0.4470 0])
% ax=gca; ax.FontSize=16;
% ax.Position=[0.8 0.9 0.0001 0.0001];
% hold off
% xlabel('Median Bias','FontSize',1)
% legend('Naive','EB','Conditional','Hybrid','Projection','Location','North')
% ylabel('CZ Count','FontSize',1)


subplot(3,2,3)
%Compare bias of different estimators
Naive_bias_scaled=Naive_bias*scaling;
Shrunk_bias_scaled=Shrinkage_bias*scaling;
cond_bias_scaled=Med_bias*scaling;
hyb_bias_scaled=Hyb_bias*scaling;
histogram(Naive_bias_scaled,'BinEdges',[-0.0125:.0025:0.0225],'FaceColor',[0.4660 0.6740 0.1880])
hold on
histogram(hyb_bias_scaled,'FaceColor',[0 0.4470 0.7410])
histogram(Shrunk_bias_scaled,'BinEdges',[-0.0125:.0025:0.0225],'FaceColor',[0.7 0.7 0.7])
histogram(cond_bias_scaled,'FaceColor',[0.6350 0.0780 0.1840])
ax=gca; ax.FontSize=16;
hold off
xlabel('Median Bias','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(c)','FontSize',24)

subplot(3,2,4)
%Compare median AE of different estimators
hyb_AE_scaled=Hyb_AE*scaling;
Shrunk_AE_scaled=Shrinkage_AE*scaling;
Naive_AE_scaled=Naive_AE*scaling;
cond_AE_scaled=Med_AE*scaling;
histogram(Naive_AE_scaled,'FaceColor',[0.4660 0.6740 0.1880])
hold on
histogram(hyb_AE_scaled,'FaceColor',[0 0.4470 0.7410])
histogram(Shrunk_AE_scaled,'FaceColor',[0.7 0.7 0.7])
histogram(cond_AE_scaled,'FaceColor',[0.6350 0.0780 0.1840])
ax=gca; ax.FontSize=16;
xlim([0,0.02])
hold off
xlabel('Median Absolute Error','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(d)','FontSize',24)

subplot(3,2,5)
%Compare coverage of different estimators
cond_cov_scaled=ET_coverage;
hyb_cov_scaled=Hyb_coverage;
Shrunk_cov_scaled=Shrinkage_coverage;
Naive_cov_scaled=Naive_coverage;
Proj_cov_scaled=Proj_coverage;
histogram(Naive_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0.4660 0.6740 0.1880])
hold on
histogram(hyb_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0 0.4470 0.7410])
histogram(Shrunk_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0.7 0.7 0.7])
histogram(Proj_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0.7410 0.4470 0])
histogram(cond_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',[0.6350 0.0780 0.1840])
ax=gca; ax.FontSize=16;
xlim([0,1])
hold off
xlabel('Coverage','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(e)','FontSize',24)

subplot(3,2,6)
%Compare median length of different estimators
cond_length_scaled=ET_Med_length*scaling;
hyb_length_scaled=Hyb_Med_length*scaling;
Shrunk_length_scaled=Shrinkage_Med_length*scaling;
Naive_length_scaled=Naive_Med_length*scaling;
Proj_length_scaled=Proj_Med_length*scaling;
histogram(Naive_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0.4660 0.6740 0.1880])
hold on
histogram(hyb_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0 0.4470 0.7410])
histogram(Shrunk_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0.7 0.7 0.7])
histogram(Proj_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0.7410 0.4470 0])
histogram(cond_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',[0.6350 0.0780 0.1840])
ax=gca; ax.FontSize=16;
xlim([0,0.11])
hold off
xlabel('Median Length','FontSize',24)
ylabel('CZ Count','FontSize',24)
legend('Conventional','Hybrid','EB','Projection','Conditional','Location','NE','FontSize',24)
title('(f)','FontSize',24)

titleprelim = sprintf('Figures/Hist plots/Hist_plot_numCZs%gR%glevel%gbeta%gweighting%gnum_draws%g',num_CZs,R_cv,level,beta,weighting,num_draws);
titleprelim = strrep(titleprelim,'.','p');
titlefig = append(titleprelim,'.fig');
%titlepdf = append(titleprelim,'.pdf');
titleeps = append(titleprelim,'.eps');

set(gcf,'PaperUnits','inches','PaperPosition',[0 0 20 16])

saveas(gcf,titlefig);
%print(titlepdf,'-dpdf','-fillpage');
%print(titlepdf,'-depsc','-fillpage');
print(titleeps,'-depsc');


%% BW Version

%NOTES: need to match order with CIs.  May also try adjusting 'LineStyle'
%to better differentiate

NAIVE=[0 0 0];
HYBRID=[0.2 0.2 0.2];
EB= [0.4 0.4 0.4];
PROJECTION=[0.8 0.8 0.8];
CONDITIONAL=[1 1 1];
GREY=[.7 .7 .7];

f=figure(2)

subplot(3,2,1)
%Plot average gains from selecting top third of tracts using naive
%naive_selection_gains=(Naivetarget-city_mean)*scaling;
naive_selection_gains=Naivetarget*scaling;
histogram(naive_selection_gains,'FaceColor',[0.2 0.2 0.2])
ax=gca;ax.FontSize=16;
xlabel('Gains from Selected Tracts','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(a)','FontSize',24)

subplot(3,2,2)
%Plot tract-level standard deviation of mobility under this simulation
%design
histogram(mobility_SD*scaling,'FaceColor',[0.2 0.2 0.2])
ax=gca;ax.FontSize=16;
xlabel('Standard Deviation of Mobility','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(b)','FontSize',24)

subplot(3,2,3)
%Compare bias of different estimators
Naive_bias_scaled=Naive_bias*scaling;
Shrunk_bias_scaled=Shrinkage_bias*scaling;
cond_bias_scaled=Med_bias*scaling;
hyb_bias_scaled=Hyb_bias*scaling;
histogram(Naive_bias_scaled,'BinEdges',[-0.0125:.0025:0.0225],'FaceColor',NAIVE)
hold on
histogram(hyb_bias_scaled,'FaceColor',HYBRID,'LineWidth',2)
histogram(Shrunk_bias_scaled,'BinEdges',[-0.0125:.0025:0.0225],'FaceColor',EB,'Linestyle','--')
histogram(cond_bias_scaled,'FaceColor',CONDITIONAL)
ax=gca; ax.FontSize=16;
hold off
xlabel('Median Bias','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(c)','FontSize',24)

subplot(3,2,4)
%Compare median AE of different estimators
hyb_AE_scaled=Hyb_AE*scaling;
Shrunk_AE_scaled=Shrinkage_AE*scaling;
Naive_AE_scaled=Naive_AE*scaling;
cond_AE_scaled=Med_AE*scaling;
histogram(Naive_AE_scaled,'FaceColor',NAIVE)
hold on
histogram(hyb_AE_scaled,'FaceColor',HYBRID,'LineWidth',2)
histogram(Shrunk_AE_scaled,'FaceColor',EB,'LineWidth',2,'Linestyle','--')
histogram(cond_AE_scaled,'FaceColor',CONDITIONAL)
ax=gca; ax.FontSize=16;
xlim([0,0.02])
hold off
xlabel('Median Absolute Error','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(d)','FontSize',24)

subplot(3,2,5)
%Compare coverage of different estimators
cond_cov_scaled=ET_coverage;
hyb_cov_scaled=Hyb_coverage;
Shrunk_cov_scaled=Shrinkage_coverage;
Naive_cov_scaled=Naive_coverage;
Proj_cov_scaled=Proj_coverage;
histogram(Naive_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',NAIVE)
hold on
histogram(hyb_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',HYBRID,'LineWidth',2)
histogram(Shrunk_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',EB,'LineWidth',2,'Linestyle','--')
histogram(Proj_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',PROJECTION,'LineWidth',2,'Linestyle',':')
histogram(cond_cov_scaled,'BinEdges',[0:.025:1],'FaceColor',CONDITIONAL)
ax=gca; ax.FontSize=16;
xlim([0,1])
hold off
xlabel('Coverage','FontSize',24)
ylabel('CZ Count','FontSize',24)
title('(e)','FontSize',24)

subplot(3,2,6)
%Compare median length of different estimators
cond_length_scaled=ET_Med_length*scaling;
hyb_length_scaled=Hyb_Med_length*scaling;
Shrunk_length_scaled=Shrinkage_Med_length*scaling;
Naive_length_scaled=Naive_Med_length*scaling;
Proj_length_scaled=Proj_Med_length*scaling;
histogram(Naive_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',NAIVE)
hold on
histogram(hyb_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',HYBRID,'LineWidth',2)
histogram(Shrunk_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',EB,'LineWidth',2,'Linestyle','--')
histogram(Proj_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',PROJECTION,'LineWidth',2,'Linestyle',':')
histogram(cond_length_scaled,'BinEdges',[0:.0025:0.11],'FaceColor',CONDITIONAL)
ax=gca; ax.FontSize=16;
xlim([0,0.11])
hold off
xlabel('Median Length','FontSize',24)
ylabel('CZ Count','FontSize',24)
legend('Conventional','Hybrid','EB','Projection','Conditional','Location','NE','FontSize',24)
title('(f)','FontSize',24)

titleprelim = sprintf('Figures/Hist plots/BWHist_plot_numCZs%gR%glevel%gbeta%gweighting%gnum_draws%g',num_CZs,R_cv,level,beta,weighting,num_draws);
titleprelim = strrep(titleprelim,'.','p');
titlefig = append(titleprelim,'.fig');
%titlepdf = append(titleprelim,'.pdf');
titleeps = append(titleprelim,'.eps');

set(gcf,'PaperUnits','inches','PaperPosition',[0 0 20 16])

saveas(gcf,titlefig);
%print(titlepdf,'-dpdf','-fillpage');
%print(titlepdf,'-depsc','-fillpage');
print(titleeps,'-depsc');

end