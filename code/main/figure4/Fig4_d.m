addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "functions"));

D = 0.0161;
tau = [30, 250, 600];
v = 0.1;

figure('Position', [200, 200, 1500, 200])
clf;

color = [42, 120, 142;
    33, 167, 130;
    122, 207, 80]/256;

for i = 1:3
    x = (v*tau(i)-3*sqrt(2*D*tau(i))):0.01:(v*tau(i)+3*sqrt(2*D*tau(i)));
    y = Gaussian(x - v*tau(i), sqrt(2*D*tau(i)), 1);
    plot(x, y, 'LineWidth', 4, 'Color', color(i,:)); hold on;
end

x = 0:0.1:80;
plot(x, linspace(0, 0, length(x)), 'LineWidth', 4, 'Color', 'k'); hold on;

set(gca, 'FontSize', 15, 'Tickdir', 'out');
ylim([0, 0.45]);
box off

