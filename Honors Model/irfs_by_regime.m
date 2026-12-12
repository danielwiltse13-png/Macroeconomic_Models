%IRFs by 

names = {'Y', 'C', 'N', 'Pi', 'ps', 'b'};
labels = {'Output', 'Consumption', 'Employment', "Inflation", 'Primary Surplus', 'Government Debt'};
shock = 'epsilon_alpha';

figure
tiledlayout(3,3)
for j = 1:length(names)
    f = [names{j} '_' shock];
    nexttile
    plot(irf1.(f), '-k', 'LineWidth', 1)
    hold on
    plot(irf2.(f), '-r', 'LineWidth', 1)
    hold on 
    plot(irf3. (f), '-b', 'LineWidth', 1)
    yline(0, ':b', 'LineWidth',1)
    hold off
    title(labels{j})
    grid on
end

lgd = legend('z = 0.17', 'z = 0.2', 'z = 0.25');
lgd.Layout.Tile = 9;

exportgraphics(gcf, 'irf_alpha_z_range.pdf')