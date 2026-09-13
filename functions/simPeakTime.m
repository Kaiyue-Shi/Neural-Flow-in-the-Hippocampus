function [mean_peakTime, std_peakTime] = simPeakTime(ncells, int_array, v, D, sigma, k, nboot)

% compute the peak time using simulated place cells and trajectory; cells
% have the same properties, evenly distributed on the track

% ncells: (1,1), number of place cells;
% int_array: (1, ntimes), tau in unit of bins
% v: (1,1), velocity, 0.102 by default
% D: (1,1), diffusion coefficient, 0.0058 by default;
% sigma: (1,1), field width in unit of meter, 0.07 by default
% k: (1,1), mean firing probability within each 1/30 timebin is 1/(kL), 10 by default
% nboot: (1,1), time of bootstrap, 100 by default

% mean_peakTime: (1,1), mean across all the bootstrap, of the time of the peak of simulated neural flow, in unit of second
% std_peakTime: (1,1), std across all the bootstrap, of peakTime

%% Parameters
if nargin < 7 || isempty(nboot), nboot = 100;   end
if nargin < 6 || isempty(k),      k = 10;     end
if nargin < 5 || isempty(sigma),  sigma = 0.07; end
if nargin < 4 || isempty(D),       D = 0.0058; end
if nargin < 3 || isempty(v),       v = 0.102;  end

L = 4;
nbins = round(L/sigma);
bin_length = L/nbins; % roughly sigma
nfield = 9;
sigma = sigma/bin_length; % sigma in unit of bins, roughly 1

% centers: (ncells, 1); unit: bins
centers = nbins * rand(ncells,1); % field center in bins: [0,40]

%% Simulated Place Cells
place = repmat(struct(),ncells,1);
for i = 1:ncells    
    % center location 0~40
    place(i).centerIndex = centers(i); % center position in unit of bin index
    place(i).centerBin = ceil(centers(i)); % center is in which bin

    % place field bin index
    binInd = (place(i).centerBin - (nfield - 1)/2):(place(i).centerBin + (nfield - 1)/2); % (1, nfield), which bins are place fields, could exceed 0~40
    place(i).fieldBin = mod(binInd - 1, nbins) + 1; % (1, nfield)

    % firing probability in place field bins
    gaussianCDF = normcdf(binInd,place(i).centerIndex,sigma) - normcdf(binInd-1,place(i).centerIndex,sigma); % (1, nfield), relative firing probability in each bin
    % assign normalized CDF
    allBinsFP = zeros(nbins,1);
    allBinsFP(place(i).fieldBin) = gaussianCDF;
    NormFP = allBinsFP/sum(allBinsFP);
    % overall firing probability
    place(i).PF = 1/(k*L); % probability of firing in a 1/30s time bin
    place(i).field = place(i).PF*nbins*NormFP;
end

%% Simulated Trajectory and Spikes
load("Traj.mat");
[genTime, genPosition] = genDiffusiveTraj(v, D, length(JG.Position));
genSpkt = genSpikes(place, genPosition, bin_length);

%% Cross-correlation with Bootstrap
[~, ~, ~, gen_irr_all] = computeSigmaBootstrap(int_array, genSpkt, nboot); % (nboot, ntimes)

%% Find Peak Time
[~, max_idx] = max(gen_irr_all, [], 2);   % (nboot, 1)
peak_time = int_array(max_idx)/30; % in unit of s, (nboot, 1)

%% Find Mean and Std of peak_time
mean_peakTime = mean(peak_time);
std_peakTime = std(peak_time);

end