center = 1.5;
sigma_array = [0.02, 0.07, 0.15];
xx = 0:0.001:4;
Field1 = exp(-(xx - center).*(xx - center)/2/sigma_array(1)/sigma_array(1));
Field2 = exp(-(xx - center).*(xx - center)/2/sigma_array(2)/sigma_array(2));
Field3 = exp(-(xx - center).*(xx - center)/2/sigma_array(3)/sigma_array(3));

color = [8, 81, 156;
    49, 130, 189;
    115, 194, 205]/256;

colorb = [186, 228, 179]/256;

figure('Position', [200, 200, 900, 200]);
clf;

h1 = plot(xx, Field1, 'LineWidth',4, 'Color', color(1,:)); hold on;
patch([xx, flip(xx)], [linspace(0,0,length(xx)), flip(Field1)], color(1,:), 'FaceAlpha',0.2, 'LineStyle','none'); hold on;

lb = 0:12;
plot(lb, zeros(length(lb),1), 'LineWidth', 6, 'Color', colorb); hold on;

xxdash = linspace(center, center, 20);
yydash = linspace(0,max(Field1),20);
plot(xxdash, yydash, 'LineWidth',2,'LineStyle','--', 'Color', color(1,:)); hold on;

xlim([1, 2]);
ylim([0, 1.2]);

title('\textbf{Place Field}', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
set(gca, 'FontSize', 20);
axis off
xticklabels([]);
yticklabels([]);
figure('Position', [200, 200, 900, 200]);
clf;

h2 = plot(xx, Field2, 'LineWidth',4, 'Color', color(2,:)); hold on;
patch([xx, flip(xx)], [linspace(0,0,length(xx)), flip(Field2)], color(2,:), 'FaceAlpha',0.2, 'LineStyle','none'); hold on;

lb = 0:12;
plot(lb, zeros(length(lb),1), 'LineWidth', 6, 'Color', colorb); hold on;

xxdash = linspace(center, center, 20);
yydash = linspace(0,max(Field2),20);
plot(xxdash, yydash, 'LineWidth',2,'LineStyle','--', 'Color', color(2,:)); hold on;

xlim([1, 2]);
ylim([0, 1.2]);

set(gca, 'FontSize', 20);
axis off
xticklabels([]);
yticklabels([]);
figure('Position', [200, 200, 900, 200]);
clf;

h1 = plot(xx, Field3, 'LineWidth',4, 'Color', color(3,:)); hold on;
patch([xx, flip(xx)], [linspace(0,0,length(xx)), flip(Field3)], color(3,:), 'FaceAlpha',0.2, 'LineStyle','none'); hold on;

lb = 0:12;
plot(lb, zeros(length(lb),1), 'LineWidth', 6, 'Color', colorb); hold on;

xxdash = linspace(center, center, 20);
yydash = linspace(0,max(Field3),20);
plot(xxdash, yydash, 'LineWidth',2,'LineStyle','--', 'Color', color(3,:)); hold on;

xlim([1, 2]);
ylim([0, 1.2]);

set(gca, 'FontSize', 20);
axis off
xticklabels([]);
yticklabels([]);
