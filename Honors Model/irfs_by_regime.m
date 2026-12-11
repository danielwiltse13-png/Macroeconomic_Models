%IRFs by 

names = {'Y', 'C', 'N', 's', 'b', 'R', 'u', 'Pi', 'ps'};
shock = 'epsilon_G';

figure
tiledlayout(3,3)
for j = 1:length(names)
    f = [names{j} '_' shock];
    nexttile
    plot(irf1.(f), '-k', 'LineWidth', 1)
    hold on
    plot(irf2.(f), '-r', 'LineWidth', 1)
    yline(0, ':b', 'LineWidth',1)
    hold off
    title(names{j})
    grid on
end

%lgd = legend('Active Monetary Passive Fiscal', 'Active Fiscal Passive Monetary');
%lgd.Layout.Tile = 9;

exportgraphics(gcf, 'irf_G_regimes.pdf')