%% Generate place cells with nonuniform centers

addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "data"));
load("spkt.mat");
load("Traj.mat");

N = 400;
L = 4; % length of track
nbins = 40;
L_bin = L/nbins; % bin length 0.2 m
nfield = 15; % bins in a field of about 1.5 m
delta_t = 1/30;
placeFireThre = round(1485*0.3); % only sample from top n firing rate
place = repmat(struct(),N,1);
sigma = 2; % 0.2m
noiseSigma = 0.05;
v = 0.102;

center_mean = 20;
center_sd = 6;
field_centers = center_mean + center_sd * randn(N,1);
[rows, cols] = size(spktJG);
mean_activity = sort(sum(spktJG, 2) / cols, 'descend');

for i = 1:N
    % center location 0~40
    place(i).centerIndex = field_centers(i); % center position in unit of bin index
    place(i).centerBin = ceil(place(i).centerIndex);
    % place field bin index
    binInd = (place(i).centerBin - (nfield - 1)/2):(place(i).centerBin + (nfield - 1)/2); % which bins are place fields
    place(i).fieldBin = mod(binInd - 1, nbins) + 1;
    % firing probability in place field bins
    gaussianCDF = normcdf(binInd,place(i).centerIndex,sigma) - normcdf(binInd-1,place(i).centerIndex,sigma); % relative firing probability in each bin
    allBinsFP = zeros(nbins,1);
    allBinsFP(place(i).fieldBin) = gaussianCDF;
    allBinsFP = allBinsFP + abs(randn(nbins,1)*noiseSigma);
    NormFP = allBinsFP/sum(allBinsFP);
    ind = randi([1,placeFireThre]);
    place(i).PF = mean_activity(ind); % probability of firing in a 1/30s time bin
    place(i).field = place(i).PF*nbins*NormFP;
end

N_sub = 40; % choose N_sub neurons in N to show the fields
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
figure
clf;
h = heatmap(totalField,'XLabel','Bin Index','YLabel','Neural Index','Title','Field of 400 Generated Place Cells','FontSize',17);
colormap('jet');
h.GridVisible = 'off';
ax = gca;
h.XDisplayLabels = nan(size(ax.XDisplayData));
h.YDisplayLabels = nan(size(ax.YDisplayData));

%% Generate trajectory and spikes

[genTime, genPosition] = genUniformTraj(v, length(JG.Position));
genSpkt = genSpikes(place, genPosition, L_bin);

%% Cross-correlation

dt = 0:30:1800;
[tau, genIr] = computeSigma(dt, genSpkt);

figure
clf;
plot(dt/30, genIr,'Marker','*','LineWidth',2);
xlim([0, 1.5*4/0.1020]);
set(gca, 'FontSize', 16);

box off
