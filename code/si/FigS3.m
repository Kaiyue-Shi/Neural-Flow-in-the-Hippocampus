addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "data"));
load("spkt.mat");
load("Traj.mat");

N = 1485;
N_place = 462;
N_nonplace = N - N_place;
L = 4; % length of track
nbins = 40;
L_bin = L/nbins; % bin length 0.2 m
nfield = 9; % bins in a field of about 1.5 m
delta_t = 1/30;
placeFireThre = round(1485*0.3); % only sample from top n firing rate
place = repmat(struct(),N,1);
sigma = 0.7; % 0.07 m
noiseSigma = 0.05;
v = 0.1020;
D = 0.0058;
[rows, cols] = size(spktJG);
mean_activity = sort(sum(spktJG, 2) / cols, 'descend');

for i = 1:N_place
    % center location 0~40
    place(i).centerIndex = rand*nbins;
    place(i).centerBin = ceil(place(i).centerIndex);
    % place field bin index
    binInd = (place(i).centerBin - (nfield - 1)/2):(place(i).centerBin + (nfield - 1)/2);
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

%% Nonplace cell

for i = (N_place+1):N    
    allBinsFP = abs(randn(nbins,1)*noiseSigma);
    NormFP = allBinsFP/sum(allBinsFP);
    ind = randi([placeFireThre, N]);
    place(i).PF = mean_activity(ind); % probability of firing in a 1/30s time bin
    place(i).field = place(i).PF*nbins*NormFP;
end

totalField = zeros(N_place,nbins);
center = zeros(N_place,1);
for i = 1:N_place
    center(i) = place(i).centerIndex;
end
[~, sortedIndex] = sort(center);
for i = 1:N_place
    totalField(i,:) = place(sortedIndex(i)).field';
    totalField(i,:) = totalField(i,:)/sum(totalField(i,:));
end

%% Generate Trajectory and Spikes

[genTime, genPosition] = genDiffusiveTraj(v, D, length(JG.Position));
genSpkt = genSpikes(place, genPosition, L_bin);

%% Cross-correlation

dt = 0:30:1800;
[tau, genIr] = computeSigma(dt, genSpkt);

figure
clf;
plot(dt/30, genIr,'Marker','*','LineWidth',2);
set(gca, 'FontSize', 16);

box off
