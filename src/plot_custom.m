function plot_custom(t,order,outdir)
% Show only test samples for the BIC choice made during training.
k = t.test;
time = t.time_s(k);
measured = t.voltage_V(k);
open = t.(sprintf('open_%dRC_V',order));
prior = t.(sprintf('prior_%dRC_V',order));
navy = [0.08 0.33 0.53];
orange = [0.75 0.30 0.03];
f = figure('Color','white','Name','Supercap Virtual Lab','Position',[80 80 900 690]);
tiledlayout(3,1,'TileSpacing','compact');
nexttile
plot(time,t.current_A(k),'Color',navy);
title(sprintf('Test interval | %d-RC selected on training data',order));
ylabel('Current (A)'); grid on
nexttile
plot(time,measured,'k',time,open(k),'--',time,prior(k),':','LineWidth',1.35);
ylabel('Voltage (V)'); grid on
legend('Measured','Open loop','KF prior','Location','best');
nexttile
plot(time,open(k)-measured,'Color',orange); hold on
plot(time,prior(k)-measured,'Color',navy);
yline(0,':','HandleVisibility','off');
ylabel('Predicted - measured (V)'); xlabel('Time (s)'); grid on
legend('Open loop','KF prior','Location','best');
exportgraphics(f,fullfile(outdir,'comparison.png'),'Resolution',200);
end
