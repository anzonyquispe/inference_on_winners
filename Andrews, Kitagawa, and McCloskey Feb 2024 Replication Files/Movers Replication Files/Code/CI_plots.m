function [] = CI_plots(num_CZs,R_cv,level,beta,weighting)

%% Load the relevant workspace 
try
  load(sprintf('Data/Saved Workspaces/CI_computation_numCZs%gR%glevel%gbeta%gweighting%g.mat',num_CZs,R_cv,level,beta,weighting))
catch
  disp('You first need to do the simulations for this set of parameters.')
end

%% Set parameters
%For the plots
NAIVE=[0.4660 0.6740 0.1880];
EB=[0.7 0.7 0.7];
CONDITIONAL=[0.6350 0.0780 0.1840];
HYBRID=[0 0.4470 0.7410];
PROJECTION=[0.7410 0.4470 0];
GREY=[.7 .7 .7];

H=15;
W=9;

%% Create Estimates and CIs
Naive_estimates_normalized=Estimates_sort(:,3)*scaling;
Hybrid_estimates_normalized=Estimates_sort(:,2)*scaling;
Conditional_estimates_normalized=Estimates_sort(:,1)*scaling;
Shrunk_estimates_normalized=estimatesshrunk_store*scaling;

Naive_Lower_normalized=Conf_lower_sort(:,6)*scaling;
Naive_Upper_normalized=Conf_upper_sort(:,6)*scaling;
Shrunk_Lower_normalized=Shrinkage_CS_lower*scaling;
Shrunk_Upper_normalized=Shrinkage_CS_upper*scaling;
Hybrid_Lower_normalized=Conf_lower_sort(:,3)*scaling;
Hybrid_Upper_normalized=Conf_upper_sort(:,3)*scaling;
Conditional_Lower_normalized=Conf_lower_sort(:,1)*scaling;
Conditional_Upper_normalized=Conf_upper_sort(:,1)*scaling;
Projection_Lower_normalized=Conf_lower_sort(:,5)*scaling;
Projection_Upper_normalized=Conf_upper_sort(:,5)*scaling;

stack=[Naive_Lower_normalized Naive_estimates_normalized Naive_Upper_normalized Shrunk_Lower_normalized Shrunk_estimates_normalized Shrunk_Upper_normalized ...
    Conditional_Lower_normalized Conditional_estimates_normalized Conditional_Upper_normalized Hybrid_Lower_normalized Hybrid_estimates_normalized Hybrid_Upper_normalized...
    Projection_Lower_normalized Naive_estimates_normalized Projection_Upper_normalized effect_sd];
[stack, I]=sortrows(stack,2,'ascend');

CZ_number=table2array(population(:,1));
names=population(ismember(CZ_number,targeted_czs)==1,2);
Sorted_names=names(I,:);
Sorted_names=table2array(Sorted_names);

%% Plot Different Confidence Sets
close all

% Figure with Naive, Hybrid, EB and Projection 
figure(1)

Rl=0;
Ru=max(Naive_Upper_normalized)+0.04;
R=Ru-Rl;
n=length(Naive_estimates_normalized);
Rl_ceil=ceil(Rl*100)/100;
Ru_floor=floor(Ru*100)/100;

ax=axes;
hold on
axis([Rl/R*W Ru/R*W 0 H+.1])
set(ax, 'XAxisLocation', 'top')
ax.YTick=1/n*H:H/n:(1+1/n)*H;
ax.YTickLabel = Sorted_names;
ax.XTick=(Rl_ceil:0.025:Ru_floor)/R*W;
ax.XTickLabel = Rl_ceil:0.025:Ru_floor+10^-8;
ax.FontSize=14;

line([0 0],[0 n+1],'Color',GREY)
height_increment=0.2;
sc1=scatter(stack(:,2)/R*W, (1:n)/n*H, 13, NAIVE, 'filled');
sc4=scatter(stack(:,11)/R*W, ((1:n)-height_increment)/n*H, 13,HYBRID, 'filled');
sc2=scatter(stack(:,5)/R*W, ((1:n)-height_increment*2)/n*H, 13,EB, 'filled');
sc5=scatter(stack(:,14)/R*W, ((1:n)-height_increment*3)/n*H, 13,PROJECTION, 'filled');

for i=1:n
    line([stack(i,1) stack(i,3)]/R*W,[i i]/n*H,'Color',NAIVE,'Linewidth',1)
    line([stack(i,10) stack(i,12)]/R*W,([i i]-height_increment)/n*H,'Color',HYBRID,'Linewidth',1)
    line([stack(i,4) stack(i,6)]/R*W,([i i]-height_increment*2)/n*H,'Color',EB,'Linewidth',1)
    line([stack(i,13) stack(i,15)]/R*W,([i i]-height_increment*3)/n*H,'Color',PROJECTION,'Linewidth',1)
end

sc6=scatter(stack(:,end)/R*W, ((1:n)-height_increment*1)/n*H, 20,'kd');

legend([sc1 sc4 sc2 sc5 sc6],{'Conventional','Hybrid','EB','Projection','Mobility SD'},'Location','SE', 'FontSize', 9)

titleprelim = sprintf('Figures/CI plots/NaiveHybridEBProjection_numCZs%gR%glevel%gbeta%gweighting%g',num_CZs,R_cv,level,beta,weighting);
titleprelim = strrep(titleprelim,'.','p');
titlefig = append(titleprelim,'.fig');
titleeps = append(titleprelim,'.eps');

set(gcf,'PaperUnits','inches','PaperPosition',[0 0 10 14])
saveas(gcf,titlefig);
print(titleeps,'-depsc');


%Figure with Naive, Conditional and Projection
figure(2)

ax=axes;
hold on
axis([Rl/R*W Ru/R*W 0 H+.1])
set(ax, 'XAxisLocation', 'top')
ax.YTick=1/n*H:H/n:(1+1/n)*H;
ax.YTickLabel = Sorted_names;
ax.XTick=(Rl_ceil:0.025:Ru_floor)/R*W;
ax.XTickLabel = Rl_ceil:0.025:Ru_floor+10^-8;
ax.FontSize=14;

line([0 0],[0 n+1],'Color',GREY)
height_increment=0.2;
sc1=scatter(stack(:,2)/R*W, (1:n)/n*H, 13, NAIVE, 'filled');
sc3=scatter(stack(:,8)/R*W, ((1:n)-height_increment*1)/n*H, 13,CONDITIONAL, 'filled');
sc5=scatter(stack(:,14)/R*W, ((1:n)-height_increment*2)/n*H, 13,PROJECTION, 'filled');

for i=1:n
    line([stack(i,1) stack(i,3)]/R*W,[i i]/n*H,'Color',NAIVE,'Linewidth',1)
    line([stack(i,7) stack(i,9)]/R*W,([i i]-height_increment*1)/n*H,'Color',CONDITIONAL,'Linewidth',1)
    line([stack(i,13) stack(i,15)]/R*W,([i i]-height_increment*2)/n*H,'Color',PROJECTION,'Linewidth',1)
end

sc6=scatter(stack(:,end)/R*W, ((1:n)-height_increment*1)/n*H, 20,'kd');

legend([sc1 sc3 sc5 sc6],{'Conventional','Conditional','Projection','Mobility SD'},'Location','SE', 'FontSize', 9)

titleprelim = sprintf('Figures/CI plots/NaiveConditionalProjection_numCZs%gR%glevel%gbeta%gweighting%g',num_CZs,R_cv,level,beta,weighting);
titleprelim = strrep(titleprelim,'.','p');
titlefig = append(titleprelim,'.fig');
titleeps = append(titleprelim,'.eps');

set(gcf,'PaperUnits','inches','PaperPosition',[0 0 10 14])
saveas(gcf,titlefig);
print(titleeps,'-depsc');

%% Plot Different Confidence Sets, Black and White
close all

% Figure with Naive, Hybrid, EB and Projection 
figure(3)

Rl=0;
Ru=max(Naive_Upper_normalized)+0.04;
R=Ru-Rl;
n=length(Naive_estimates_normalized);
Rl_ceil=ceil(Rl*100)/100;
Ru_floor=floor(Ru*100)/100;

ax=axes;
hold on
axis([Rl/R*W Ru/R*W 0 H+.1])
set(ax, 'XAxisLocation', 'top')
ax.YTick=1/n*H:H/n:(1+1/n)*H;
ax.YTickLabel = Sorted_names;
ax.XTick=(Rl_ceil:0.025:Ru_floor)/R*W;
ax.XTickLabel = Rl_ceil:0.025:Ru_floor+10^-8;
ax.FontSize=14;

line([0 0],[0 n+1],'Color',GREY)
height_increment=0.2;
sc1=scatter(stack(:,2)/R*W, (1:n)/n*H, 16, [0 0 0], 'filled','^');
sc4=scatter(stack(:,11)/R*W, ((1:n)-height_increment)/n*H, 16,[0.2 0.2 0.2], 'filled','o');
sc2=scatter(stack(:,5)/R*W, ((1:n)-height_increment*2)/n*H, 16,[0.4 0.4 0.4], 'filled','s');
sc5=scatter(stack(:,14)/R*W, ((1:n)-height_increment*3)/n*H, 16,[0.6 0.6 0.6], 'filled','d');

for i=1:n
    line([stack(i,1) stack(i,3)]/R*W,[i i]/n*H,'Color', [0 0 0],'Linewidth',1)
    line([stack(i,10) stack(i,12)]/R*W,([i i]-height_increment)/n*H,'Color',[0.2 0.2 0.2],'Linewidth',1)
    line([stack(i,4) stack(i,6)]/R*W,([i i]-height_increment*2)/n*H,'Color',[0.4 0.4 0.4],'Linewidth',1)
    line([stack(i,13) stack(i,15)]/R*W,([i i]-height_increment*3)/n*H,'Color',[0.6 0.6 0.6],'Linewidth',1)
end

sc6=scatter(stack(:,end)/R*W, ((1:n)-height_increment*1)/n*H, 20,'kd');

legend([sc1 sc4 sc2 sc5 sc6],{'Conventional','Hybrid','EB','Projection','Mobility SD'},'Location','SE', 'FontSize', 9)

titleprelim = sprintf('Figures/CI plots/BWNaiveHybridEBProjection_numCZs%gR%glevel%gbeta%gweighting%g',num_CZs,R_cv,level,beta,weighting);
titleprelim = strrep(titleprelim,'.','p');
titlefig = append(titleprelim,'.fig');
titleeps = append(titleprelim,'.eps');

set(gcf,'PaperUnits','inches','PaperPosition',[0 0 10 14])
saveas(gcf,titlefig);
print(titleeps,'-depsc');
end