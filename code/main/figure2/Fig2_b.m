addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "data"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "data", "derived"));
load("spkt.mat");
load("isPlace.mat");

int = [0:10:50, 60:5:75, 76:85, 90:5:125, 150:50:1800];
placeInd = find(isPlace==1);
nonPlaceInd = find(isPlace==0);

%% Place

spktPlace = spktJG(placeInd, :);
nboot = 100;
[tau, irr_mean_place, irr_std_place, irr_all_place] = computeSigmaBootstrap(int, spktPlace, nboot);

%% Non-place

spktNonPlace = spktJG(nonPlaceInd, :);
nboot = 100;
[~, irr_mean_non, irr_std_non, irr_all_non] = computeSigmaBootstrap(int, spktNonPlace, nboot);

figure('Position', [200, 200, 540, 400])
clf;

index = [1:7, 17, 28, 29:62];
tau_plot = tau(index);

%% Place

irr_mean_place_plot = irr_mean_place(index);
irr_std_place_plot = irr_std_place(index);

plot(tau, irr_mean_place, 'LineWidth', 3.5, 'Color', [117, 107, 177]/256); hold on; % [111, 166, 207]/256
errorbar(tau_plot, irr_mean_place_plot, 3*irr_std_place_plot, 'Marker', '*', 'MarkerSize', 4, 'LineStyle', 'none', 'Color', [117, 107, 177]/256, 'LineWidth', 2); % [111, 166, 207]/256

%% Non-place

irr_mean_non_plot = irr_mean_non(index);
irr_std_non_plot = irr_std_non(index);

plot(tau, irr_mean_non, 'LineWidth', 2, 'Color', [49, 130, 189]/256); hold on; % [120, 198, 121]/256
errorbar(tau_plot, irr_mean_non_plot, 3*irr_std_non_plot, 'Marker', '*', 'MarkerSize', 4, 'LineStyle', 'none', 'Color', [49, 130, 189]/256, 'LineWidth', 2); % [120, 198, 121]/256

xlim([0, 60]);
ylim([0, 0.36]);
set(gca, 'FontSize', 13, 'Tickdir', 'out');
box off;
legend('FontSize', 17, 'box', 'off');
