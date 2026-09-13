function [tau, irr_mean, irr_std, irr_all] = computeSigmaBootstrap(int, spkt, nboot)

% compute Sigma at int from spkt with bootstrap uncertainty
%
% int: (1, n_tau); tau in unit of bin numbers
% spkt: (ncells, ntimes); spike trains
% nboot: number of bootstrap samples (default: 1000)
%
% tau: (1, n_tau); in unit of seconds
% irr_mean: (1, n_tau); mean Sigma(tau) across bootstrap
% irr_std: (1, n_tau); std of Sigma(tau) across bootstrap
% irr_all: (nboot, n_tau); all bootstrap samples

if nargin < 3
    nboot = 100;
end

[ncells, ntimes] = size(spkt);

tau = int / 30;  % unit: s
n_tau = length(int);

irr_all = zeros(nboot, n_tau);

for k = 1:n_tau
    interval = int(k);
    end_idx = ntimes - interval;
    
    % original A, B
    A_full = spkt(:, 1:end_idx);           % ncells x end_idx
    B_full = spkt(:, 1+interval:ntimes);   % ncells x end_idx
    
    for b = 1:nboot
        % sample {end_idx} column indexes with replacement
        idx = randi(end_idx, 1, end_idx);  % (1, end_idx)
        
        % keep the pairing between A and B
        A = A_full(:, idx);
        B = B_full(:, idx);
        
        % C(i,j) = mean(A(i,:) .* B(j,:)) = <x_i(t)*x_j(t+tau)>
        C = (A * B') / end_idx;
        D = C - C';         
        irr_all(b, k) = sum(sum(triu(D).^2)); 
    end

end

irr_mean = mean(irr_all, 1);   % (1, n_tau)
irr_std = std(irr_all, 0, 1);  % (1, n_tau)

end