addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "..", "functions"));

L = 4;
v = 0.1020;
sigma = 0.20; % Gaussian width in meter
tau_array = 0:0.1:60;
delta = 1;
y_array = -3*sigma:0.01:3*sigma;
K = 10;
color = [253, 190, 133;
    230, 85, 13;
    166, 54, 3]/256;
T = L/v;

%% No Diffusion

CijPos1 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau-delta-k*L, sigma, K);
    end
    
    
    CijPos1(i) = sum(integrate_y)*0.01;
end
CijPos1 = CijPos1/L;

CijNeg1 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau+delta-k*L, sigma, K);
    end
    
    CijNeg1(i) = sum(integrate_y)*0.01;
end
CijNeg1 = CijNeg1/L;

figure('Position', [200, 200, 600, 300]);
clf;

CijPos1(1) = 0;
CijNeg1(1) = 0;

lb = 0:60;
plot(lb, zeros(length(lb),1), 'LineWidth',2, 'Color', 'k'); hold on;

plot(tau_array, CijPos1-CijNeg1, 'LineWidth',3,'Color', color(1,:));

set(gca, 'FontSize', 18, 'Tickdir', 'out');
xlim([0, 1.5*T]);
xticks(0:10:50);
box off

%% D=0.0058

D=0.0058;
CijPos2 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    sigma_D = sqrt(2*D*tau);
    l_array = linspace(v*tau-3*sigma_D, v*tau+3*sigma_D, 101);
    integrate_y = zeros(length(y_array),1);
    for j = 1:length(y_array)
        y = y_array(j);
        integrate_l = zeros(1, length(l_array));
        for k = -1:3
            integrate_l = integrate_l + Gaussian(l_array-v*tau, sigma_D, 1).*Gaussian(l_array+y-delta-k*L, sigma, K);
        end
        result_l = sum(integrate_l) * (l_array(2)-l_array(1));
        integrate_y(j) = Gaussian(y, sigma, K)*result_l;
    end
    CijPos2(i) = sum(integrate_y) * (y_array(2)-y_array(1));
end
CijPos2 = CijPos2/L;

CijNeg2 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    sigma_D = sqrt(2*D*tau);
    l_array = linspace(v*tau-3*sigma_D, v*tau+3*sigma_D, 101);
    integrate_y = zeros(length(y_array),1);
    for j = 1:length(y_array)
        y = y_array(j);
        integrate_l = zeros(1, length(l_array));
        for k = 0:4
            integrate_l = integrate_l + Gaussian(l_array-v*tau, sigma_D, 1).*Gaussian(l_array+y+delta-k*L, sigma, K);
        end
        result_l = sum(integrate_l) * (l_array(2)-l_array(1));
        integrate_y(j) = Gaussian(y, sigma, K)*result_l;
    end
    CijNeg2(i) = sum(integrate_y) * (y_array(2)-y_array(1));
end
CijNeg2 = CijNeg2/L;

figure('Position', [200, 200, 600, 300]);
clf;

CijPos2(1) = 0;
CijNeg2(1) = 0;

lb = 0:60;
plot(lb, zeros(length(lb),1), 'LineWidth',2, 'Color', 'k'); hold on;

plot(tau_array, CijPos2-CijNeg2, 'LineWidth',3,'Color', color(2,:));

set(gca, 'FontSize', 18, 'Tickdir', 'out');
xlim([0, 1.5*T]);
xticks(0:10:50);
ylim([-0.002, 0.003]);

box off

%% D=0.015

D = 0.015;
CijPos3 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    sigma_D = sqrt(2*D*tau);
    l_array = linspace(v*tau-3*sigma_D, v*tau+3*sigma_D, 101);
    integrate_y = zeros(length(y_array),1);
    for j = 1:length(y_array)
        y = y_array(j);
        integrate_l = zeros(1, length(l_array));
        for k = -1:3
            integrate_l = integrate_l + Gaussian(l_array-v*tau, sigma_D, 1).*Gaussian(l_array+y-delta-k*L, sigma, K);
        end
        result_l = sum(integrate_l) * (l_array(2)-l_array(1));
        integrate_y(j) = Gaussian(y,sigma, K)*result_l;
    end
    CijPos3(i) = sum(integrate_y)*0.01;
end
CijPos3 = CijPos3/L;

CijNeg3 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    sigma_D = sqrt(2*D*tau);
    l_array = linspace(v*tau-3*sigma_D, v*tau+3*sigma_D, 101);
    integrate_y = zeros(length(y_array),1);
    for j = 1:length(y_array)
        y = y_array(j);
        integrate_l = zeros(1, length(l_array));
        for k = 0:4
            integrate_l = integrate_l + Gaussian(l_array-v*tau, sigma_D, 1).*Gaussian(l_array+y+delta-k*L, sigma, K);
        end
        result_l = sum(integrate_l) * (l_array(2)-l_array(1));
        integrate_y(j) = Gaussian(y,sigma, K)*result_l;
    end
    CijNeg3(i) = sum(integrate_y)*0.01;
end
CijNeg3 = CijNeg3/L;

figure('Position', [200, 200, 600, 300]);
clf;

CijPos3(1) = 0;
CijNeg3(1) = 0;

lb = 0:60;
plot(lb, zeros(length(lb),1), 'LineWidth',2, 'Color', 'k'); hold on;

h3 = plot(tau_array, CijPos3-CijNeg3, 'LineWidth',3,'Color', color(3,:));

set(gca, 'FontSize', 18, 'Tickdir', 'out');
xlim([0, 1.5*T]);
xticks(0:10:50);
ylim([-0.001, 0.002]);
ax = gca;
ax.YAxis.Exponent = -3;

box off
