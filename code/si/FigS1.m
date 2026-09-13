% load data
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "data"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "data", "derived"));
load("spkt.mat");
load("isPlace.mat");
% parameters
N_place = sum(isPlace);
[rows, cols] = size(spktJG);
placeInd = find(isPlace);
tau_array = 0:5:4500;

%% Place cells

auto_place = zeros(N_place, length(tau_array));
for i = 1:N_place
    cell_idx = placeInd(i);
    for j = 1:length(tau_array)
        int = tau_array(j);
        auto_place(i,j) = mean(spktJG(cell_idx, 1:cols-int) .* spktJG(cell_idx, 1+int:cols));
    end
    % normalize by tau=0
    auto_place(i, :) = auto_place(i, :) / auto_place(i, 1);
end

figure('Position', [200, 200, 500, 400])
clf;

plot(tau_array/30, mean(auto_place), 'LineWidth', 2);
xticks(0:40:120);
ylim([0, 0.1]);
box off
set(gca, 'FontSize', 15, 'Tickdir', 'out');

figure('Position', [200, 200, 600, 900])
clf;

imagesc(auto_place);
clim([0, 0.2]);
colormap('jet');
c = colorbar;
c.Ticks = [0, 0.1, 0.2];
set(gca, 'XTick', [], 'YTick', [1, 200, 462]);
set(gca, 'FontSize', 16);
set(gca, 'TickDir', 'out');


N_nonplace = rows - N_place;
nonplaceInd = find(~isPlace);
auto_nonplace = zeros(N_nonplace, length(tau_array));
for i = 1:N_nonplace
    cell_idx = nonplaceInd(i);
    for j = 1:length(tau_array)
        int = tau_array(j);
        auto_nonplace(i,j) = mean(spktJG(cell_idx, 1:cols-int) .* spktJG(cell_idx, 1+int:cols)); %  - mean(spktJG(cell_idx, :))^2
    end
    % normalize by tau=0
    auto_nonplace(i, :) = auto_nonplace(i, :) / auto_nonplace(i, 1);
end

figure('Position', [200, 200, 500, 400])
clf;

plot(tau_array/30, mean(auto_nonplace), 'LineWidth', 2);
xticks(0:40:120);
ylim([0, 0.1]);
box off
set(gca, 'FontSize', 15, 'Tickdir', 'out');

figure('Position', [200, 200, 600, 900])
clf;

imagesc(auto_nonplace);
clim([0, 0.2]);
colormap('jet');
c = colorbar;
c.Ticks = [0, 0.1, 0.2];
set(gca, 'XTick', [], 'YTick', [1, 500, 1000]);
set(gca, 'FontSize', 16);
set(gca, 'TickDir', 'out');