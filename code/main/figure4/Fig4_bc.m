%% Generate place cells with varying centers, widths, firing probabilities and field noise

addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "data"));

N = 462;
k = 10;
v = 0.102;
L = 4; % length of track
nbins = 40;
bin_length = L/nbins; % bin length 0.1 m
nfield = 19; % bins in a field of about 1.9 m, because sigma_max is 0.3m; must be odd

%% centers: \mu~ Uniform{0, 4}m

%% widths: \sigma~ Uniform{0.1, 0.3}m

%% mean firing probability within each 1/30 timebin: r ~ Uniform 1/(kL)*{50%, 150%}

%% field noise: \rho(x) = 0.01 * |\zeta|

% centers: (N,1); unit: bins
centers = nbins * rand(N,1); % field center in bins: [0,40]
% sigma: (N,1); unit: bins
sigma = 1 + 2*rand(N,1); % field width: Uniform{0.1m, 0.3m}, 1 bins ~ 3 bins
% FP_mean: (N,1); unit: no
FP_mean = 1/(k*L) * (0.5 + rand(N,1)); % mean firing probability within each 1/30s timebin: 1/40 * uniform{50%, 150%}
noiseSigma = 0.01;

place = repmat(struct(),N,1);
for i = 1:N    
    % center location 0~40
    place(i).centerIndex = centers(i); % center position in unit of bin index
    place(i).centerBin = ceil(centers(i)); % center is in which bin

    % place field bin index
    binInd = (place(i).centerBin - (nfield - 1)/2):(place(i).centerBin + (nfield - 1)/2); % (1, nfield), which bins are place fields, could exceed 0~40
    place(i).fieldBin = mod(binInd - 1, nbins) + 1; % (1, nfield)

    % firing probability in place field bins
    gaussianCDF = normcdf(binInd,place(i).centerIndex,sigma(i)) - normcdf(binInd-1,place(i).centerIndex,sigma(i)); % (1, nfield), relative firing probability in each bin
    % assign normalized CDF
    allBinsFP = zeros(nbins,1);
    allBinsFP(place(i).fieldBin) = gaussianCDF;
    NormFP = allBinsFP/sum(allBinsFP);
    % overall firing probability
    place(i).PF = FP_mean(i); % probability of firing in a 1/30s time bin
    place(i).field = place(i).PF*nbins*NormFP;
    % add noise to field
    place(i).field = place(i).field + abs(randn(nbins,1)*noiseSigma);
end

%% Normalized Fields

N_sub = 50; % choose N_sub neurons in N to show the fields
ind = randperm(N, N_sub);
ind = sort(ind); % small to large

totalField = zeros(N_sub,nbins);
center = zeros(N,1);
for i = 1:N
    center(i) = place(i).centerIndex;
end
[~, sortedIndex] = sort(center);

for i = 1:N_sub
    totalField(i,:) = place(sortedIndex(ind(i))).field';
    totalField(i,:) = totalField(i,:)/sum(totalField(i,:));
end

figure('Position', [200, 200, 600, 450])
clf;

h = heatmap(totalField);
colormap('jet');
h.GridVisible = 'off';
ax = gca;
h.XDisplayLabels = nan(size(ax.XDisplayData));
h.YDisplayLabels = nan(size(ax.YDisplayData));
h.YDisplayLabels{1} = '1';
h.YDisplayLabels{10} = '10';
h.YDisplayLabels{20} = '20';
h.YDisplayLabels{30} = '30';
h.YDisplayLabels{40} = '40';
h.YDisplayLabels{50} = '50';
set(gca, 'FontSize', 20);


%% Generate Trajectory and Spikes

load("Traj.mat");
[genTime, genPosition] = genUniformTraj(v, length(JG.Position));
genSpkt = genSpikes(place, genPosition, bin_length);

%% Cross-correlation

dt = 0:30:1800;
[tau, genIr] = computeSigma(dt, genSpkt);

figure('Position', [200, 200, 600, 400])
clf;

plot(tau, genIr,'LineWidth',4, 'Color', [253, 190, 133]/256);
xlim([0, 1.5 * L/v]);
set(gca, 'FontSize', 16);
set(gca, 'TickDir', 'out');
box off

