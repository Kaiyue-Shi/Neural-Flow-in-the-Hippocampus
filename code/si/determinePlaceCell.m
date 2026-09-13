% load data
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "data"));
load("spkt.mat");
load("Traj.mat")

[rows, cols] = size(spktJG);
cells = repmat(struct(), rows, 1);
nbins = 40;
binWidth = 4/nbins;
fieldBins = 3;
fieldWidth = binWidth*fieldBins;
bins = zeros(nbins,cols);
for i = 1:nbins
    for j = 1:cols
        if JG.Position(j)>=binWidth*(i-1) && JG.Position(j)<=binWidth*i
            bins(i,j)=1;
        end
    end
end
Pbins = sum(bins,2)/cols;

for i = 1:rows
    % Mean Firing Rate: Firing Probability in each time bin
    cells(i).FR = sum(spktJG(i,:))/cols;
    
    % Conditioned Firing Rate in Each Bin
    cells(i).binsFR = zeros(nbins,1);
    for j = 1:nbins
        cells(i).binsFR(j) = sum(spktJG(i,bins(j,:)==1))/sum(bins(j,:));
    end
    
    % Score: exceed how many false cells
    cells(i).score = zeros(nbins,1);
end

for k = 1:1000 % shuffle times
    % circular shift activity
    shiftInt = randi([90, cols]);
    spkt_shift = circshift(spktJG, shiftInt, 2);
    
    % false cells
    genCells = repmat(struct(), rows, 1);
    for i = 1:rows
        % Firing Rate in Each Bin
        genCells(i).binsFR = zeros(nbins,1);
        for j = 1:nbins
            genCells(i).binsFR(j) = sum(spkt_shift(i,bins(j,:)==1))/sum(bins(j,:));
        end
        cells(i).score = cells(i).score + (cells(i).binsFR-genCells(i).binsFR>0);
    end
end

%% Determine Place Cell

isPlace = zeros(rows,1);
fieldBins = 3;
for i = 1:rows
    scores = cells(i).score;
    binInd = (scores>=950);
    clusters = Fields(binInd); % Fields is a function to find out consecutive bins that are 1
    fieldInd = find(clusters(:,2)>=fieldBins);
    cells(i).Fields = [];
    if length(fieldInd)>=1
        isPlace(i) = 1;
        cells(i).Fields = clusters(fieldInd,:);
    end
    cells(i).FieldNum = length(fieldInd);
end

%% How many fields

oneField = 0;
twoField = 0;
threeField = 0;
for i = 1:rows
    switch cells(i).FieldNum
        case 1
            oneField = oneField + 1;
        case 2
            twoField = twoField + 1;
        case 3
            threeField = threeField + 1;
    end
end
disp(['Cells with one field: ', num2str(oneField)]);
disp(['Cells with two fields: ', num2str(twoField)]);
disp(['Cells with three fields: ', num2str(threeField)]);

%% Mean Field Width

expFieldWidth = 0;
fieldNum = 0;
for i = 1:1485
    if cells(i).FieldNum == 0
        continue
    end
    
    for j = 1:cells(i).FieldNum
        fieldNum = fieldNum + 1;
        expFieldWidth = expFieldWidth + cells(i).Fields(j,2)*binWidth;
    end
end
expFieldWidth = expFieldWidth/fieldNum;
disp(['Experimental field width: ', num2str(expFieldWidth)]);
sigma = expFieldWidth/6;
disp(['Sigma estimated from experiment: ', num2str(sigma)]);

function y = Fields(x)
N = length(x);
k = x - circshift(x,1);
starts = find(k==1);
ends = find(k==-1);
if length(starts)>=1
    if starts(1)>ends(1)
        ends = circshift(ends, -1);
    end
end
y = zeros(length(starts),2);
y(:,1) = starts;
y(:,2) = mod(ends-starts, N);
end
