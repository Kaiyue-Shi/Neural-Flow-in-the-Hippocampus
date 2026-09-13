addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "data"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "data", "derived"));
load("cells.mat");

figure('Position', [200, 200, 600, 200]);
clf;

i = 353; 
j = 783;
k = 315;
l = 1371;
icolor = [115, 76, 129]/256;
jcolor = [107, 174, 214]/256;
kcolor = [27, 174, 125]/256;
lcolor = [217, 95, 14]/256;

shift = -10;
ibins = circshift(cells(i).binsFR, shift);
jbins = circshift(cells(j).binsFR, shift);
kbins = circshift(cells(k).binsFR, shift);
lbins = circshift(cells(l).binsFR, shift);

bar((1:40)*0.1-0.55, lbins, 'FaceColor', lcolor, 'EdgeAlpha', 0, 'FaceAlpha', 0.8); hold on;

bar((1:40)*0.1-0.55, jbins, 'FaceColor', jcolor, 'EdgeAlpha', 0); hold on;

bar((1:40)*0.1-0.55, kbins, 'FaceColor', kcolor, 'EdgeAlpha', 0); hold on;

bar((1:40)*0.1-0.55, ibins, 'FaceColor', icolor, 'EdgeAlpha', 0);hold on;

set(gca, 'FontSize', 15, 'Tickdir', 'out');
xticks(0:1:3);
yticks(0:0.2:0.4);
ylim([0, 0.4]);
box off

load("spkt.mat");
dt = 0:1200;
[rows, cols] = size(spktJG);
irr12 = zeros(length(dt),1);
irr13 = zeros(length(dt),1);
irr14 = zeros(length(dt),1);
nbins = 40;
binWidth = 4/nbins;
L = 4;

for m = 1:length(dt)
    interval = dt(m);
    irr12(m) = mean( spktJG(i,1:cols-interval).*spktJG(j,1+interval:cols) ) - mean( spktJG(j,1:cols-interval).*spktJG(i,1+interval:cols));
end

for m = 1:length(dt)
    interval = dt(m);
    irr13(m) = mean( spktJG(i,1:cols-interval).*spktJG(k,1+interval:cols) ) - mean( spktJG(k,1:cols-interval).*spktJG(i,1+interval:cols));
end

for m = 1:length(dt)
    interval = dt(m);
    irr14(m) = mean( spktJG(i,1:cols-interval).*spktJG(l,1+interval:cols) ) - mean( spktJG(l,1:cols-interval).*spktJG(i,1+interval:cols));
end

figure('Position', [200, 200, 600, 200]);
clf;

v = 0.1;

plot(dt/30, irr12, 'LineWidth', 3, 'Color', [66, 138, 201]/256); hold on;
plot(dt/30, irr13, 'LineWidth', 3, 'Color', [27, 174, 125]/256); hold on;
plot(dt/30, irr14, 'LineWidth', 3, 'Color', [217, 95, 14]/256); hold on;
plot(dt/30, zeros(length(dt), 1), 'LineWidth', 2, 'Color', 'k'); hold on;

set(gca, 'FontSize', 15, 'Tickdir', 'out');
xlim([0, 40]);
box off;
