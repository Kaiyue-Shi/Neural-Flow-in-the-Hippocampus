addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "data"));
load("spkt.mat");
int = [0:10:50, 60:5:75, 76:85, 90:5:125, 150:50:1800]; % (1,ntimes)

%% Compute \Sigma from Spkt

%% Bootstrap

nboot = 100;
[tau, irr_mean, irr_std, irr_all] = computeSigmaBootstrap(int, spktJG, nboot); % all (1,ntimes)

%% Shuffled Spkt

[rows, cols] = size(spktJG);
spkt_shift = zeros(rows, cols);
shiftInt = randi([1, cols], rows, 1);
for i = 1:rows
    spkt_shift(i, :) = circshift(spktJG(i, :), shiftInt(i));
end

%% Bootstrap

nboot = 100;
[~, irr_mean_shuffle, irr_std_shuffle, irr_all_shuffle] = computeSigmaBootstrap(int, spkt_shift, nboot);

figure('Position', [200, 200, 540, 400])
clf;

index = [1:7, 17, 28, 29:62];
tau_plot = tau(index);

%% Null

irr_mean_shuffle_plot = irr_mean_shuffle(index);
irr_std_shuffle_plot = irr_std_shuffle(index);

plot(tau, irr_mean_shuffle, 'LineWidth', 2, 'Color', [254, 217, 142]/256); hold on;
errorbar(tau_plot, irr_mean_shuffle_plot, 3*irr_std_shuffle_plot, 'Marker', '*', 'MarkerSize', 4, 'LineStyle', 'none', 'Color', [254, 217, 142]/256, 'LineWidth', 2);

%% Observed

irr_mean_plot = irr_mean(index);
irr_std_plot = irr_std(index);

plot(tau, irr_mean, 'LineWidth', 3.5, 'Color', [217, 95, 14]/256); hold on;
errorbar(tau_plot, irr_mean_plot, 3*irr_std_plot, 'Marker', '*', 'MarkerSize', 4, 'LineStyle', 'none', 'Color', [217, 95, 14]/256, 'LineWidth', 2);

set(gca, 'FontSize', 13, 'Tickdir', 'out');
xlim([0, 60]);
ylim([0, 0.61]);
legend('FontSize', 17, 'box', 'off');
box off
