function [tau, irr] = computeSigma(int, spkt)

% compute Sigma at int from spkt

% int: (1, n_tau); tau in unit of bin numbers
% spkt: (ncells, ntimes); spike trains

% tau: (1, n_tau); in unit of seconds
% irr: (1, n_tau); Sigma(tau)

[ncells, ntimes] = size(spkt);

tau = int / 30; % unit:s
irr = zeros(size(int));
for k = 1:length(int)
    interval = int(k);
    end_idx = ntimes - interval;

    A = spkt(:, 1:end_idx);        % ncells x (ntimes-interval)
    B = spkt(:, 1+interval:ntimes);    % ncells x (ntimes-interval)

    % C(i,j) = mean(A(i,:) .* B(j,:)) = <x_i(t)*x_j(t+tau)>
    C = (A * B') / end_idx;

    % D(i,j) = C(i,j) - C(j,i)
    D = C - C';
    irr(k) = sum(sum(triu(D).^2)); % only upper triangle
end