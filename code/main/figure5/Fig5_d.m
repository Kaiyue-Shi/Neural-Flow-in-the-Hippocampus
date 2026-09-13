%% load data

addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "data"));
load("spkt.mat");

%% parameters

ncells = 1000;
L = 4;
D = 0.0058;
v = 0.1020;
sigma_array = [0.01, 0.03, 0.05, 0.09, 0.11, 0.13, 0.16, 0.2];
K = 10;
[~, ntimes] = size(spktJG);

%% use the same int_array (tau_array) for both experimental and simulated \Sigma

int_array = 20:5:230; % (1, ntimes)
n_tau = length(int_array);

%% same bootstrap times for both

nboot = 100;

%% Experimental Peak Time Uncertainty

[tau_array, irr_mean, irr_std, irr_all] = computeSigmaBootstrap(int_array, spktJG, nboot); % first three: (1,ntimes); irr_all: (nboot, ntimes)
[~, max_idx] = max(irr_all, [], 2);   % (nboot, 1)
peak_time = int_array(max_idx)/30; % (nboot, 1), in unit of s

mean_peakTime_array = zeros(length(sigma_array),1);
std_peakTime_array = zeros(length(sigma_array),1);
for i = 1:length(sigma_array)
    sigma = sigma_array(i);
    [mean_peakTime_array(i), std_peakTime_array(i)] = simPeakTime(ncells, int_array, v, D, sigma, K, nboot);
end
%% Figure
figure('Position',[200, 200, 500, 400])
clf;

tau_min = 2.5129*D/v/v;
% lower bound for peak time
plot([0, 21], [tau_min, tau_min], 'LineWidth', 2, 'LineStyle', '--', 'Color', [150, 150, 150]/256); hold on;
% analytical
f = @(s,t) (1 + v.*v.*t.*(2.*s./100.*s./100 + D.*t) ./ D ./ (s./100.*s./100 + D.*t)) ...
           .* exp(-v.*v.*t.*t ./ 2 ./ (s./100.*s./100 + D.*t)) - 1;
fimplicit(f, [0, 25, 1, 7], 'LineWidth', 5, 'Color', [102, 194, 164]/256); hold on;
% simulated
errorbar(sigma_array*100, mean_peakTime_array, 3*std_peakTime_array, ...
    'Marker', '^', 'MarkerSize', 13, 'Color', [253, 141, 60]/256, 'MarkerFaceColor', [253, 141, 60]/256, ...
    'LineStyle', 'none', 'LineWidth', 2); hold on;
% experiment
mean_peak_time = mean(peak_time);
std_peak_time = std(peak_time);
errorbar(7, mean_peak_time, 3*std_peak_time, ...
    'Marker', 'pentagram', 'MarkerSize', 23, 'Color', [153, 52, 4]/256, 'MarkerFaceColor', [153, 52, 4]/256, 'MarkerEdgeColor', [153, 52, 4]/256, ...
    'LineWidth', 2); hold on;

xlim([0, 21]);
set(gca, 'FontSize', 15, 'Tickdir', 'out');
box off

