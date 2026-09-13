function spkt = genSpikes(place, Position, bin_length)

% generate spike train of n place cells given mouse's trajectory

% place: (ncells,1) struct; place cell info
% Position: (1, ntimes); mouse trajectory
% bin_length: (1,1); spatial bin width of place cell, 0.1m default

% spkt: (ncells, ntimes); spike train

ncells = length(place);
ntimes = length(Position);

spkt = zeros(ncells, ntimes);
for j = 1:ntimes
    pos = Position(j);
    if pos == 0
        pos = 0.01; % in case posBin=0
    end
    posBin = ceil(pos/bin_length); % 1~40
    for i = 1:ncells
        ProbFiring = place(i).field(posBin);
        Prand = rand;
        if Prand >=ProbFiring
            continue
        else
            spkt(i,j) = 1;
        end
    end
end