%% Fit model Parameters to \Sigma(\tau) Curve

%% Load data

addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "data"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "data", "derived"));
load("spkt.mat");
load("isPlace.mat");

%% Experiment curve parameters

int = [0:10:50, 60:5:75, 76:85, 90:5:125, 150:50:1800];
placeInd = find(isPlace==1);

%% Simulation curve parameters

L = 4;
v = 0.1020;
N = 462;
T = L/v;
tau_array = 0:0.2:60;

%% Experimental place cell \Sigma(\tau)

spktPlace = spktJG(placeInd, :);
[tau_place, irr_place] = computeSigma(int, spktPlace);

%% Tune D using the envelope line

sigma = 0.07;
K = 10;
D_array = [0.001, 0.0058, 0.015];

figure('Position', [200, 200, 700, 200])
clf;

for i = 1:length(D_array)
    D = D_array(i);
    I_tau = N*(N-1)/2 / sqrt(2*pi) / K^4 / L^3 ./ sqrt(sigma^2 + D*tau_array);

    subplot(1, length(D_array), i)
    plot(tau_place, irr_place, 'LineWidth', 2); hold on;
    plot(tau_array, I_tau / I_tau(11) * irr_place(7), 'LineWidth', 2); hold on; % normalize by tau = 2s
    xlim([0, 60]);
    ylim([0, 0.4]);
    title(['D = ', num2str(D_array(i)*10^4), ' cm^2/s']);
    set(gca, 'FontSize', 12);
    if i == 1
        legend('Experiment', 'Model', 'box', 'off', 'FontSize', 12, 'Location', 'best');
    end
end

%% Tune \sigma and K using 0~10s analytical expression

D = 0.0058;
sigma_array = [0.02, 0.06, 0.15]; % Gaussian width in meter
K_array = [5, 10.6, 15];

sigma_K = repmat(struct(), length(sigma_array), length(K_array));

for i = 1:length(sigma_array)
    sigma = sigma_array(i);
    for j = 1:length(K_array)
        K = K_array(j);

        A = N*(N-1)/2 / sqrt(2*pi) / K^4 / L^3;

        sigma_K(i,j).sigma = sigma;
        sigma_K(i,j).K = K;
        sigma_K(i,j).I_tau = A ./ sqrt(sigma^2 + D*tau_array) .* (1 - exp(- v^2 * tau_array.^2 / 2 ./ (sigma^2 + D*tau_array)));
    end
end

figure('Position', [200, 200, 700, 700]);
clf;

[rows, cols] = size(sigma_K);

for i = 1:rows
    for j = 1:cols
        subplot(rows, cols, (i-1)*cols + j)
        plot(tau_place, irr_place, 'LineWidth', 2); hold on;
        plot(tau_array, sigma_K(i,j).I_tau, 'LineWidth', 2); hold on;
        xlim([0, 10]);
        title(['\sigma = ', num2str(sigma_K(i,j).sigma*100), ' cm, K = ', num2str(sigma_K(i,j).K)]);
        set(gca, 'FontSize', 12);
        if i == 3 && j == 1
            legend('Experiment', 'Model', 'box', 'off', 'FontSize', 12, 'Location', 'best');
        end
    end
end
