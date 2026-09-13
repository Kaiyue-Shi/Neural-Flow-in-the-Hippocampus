L = 4;
v= 0.1020;
sigma = 0.20; % Gaussian width in meter
D_array = [0, 0.0058, 0.015];
tau_array = 0:(1/3):60;
delta_array = 0:0.1:L/2;
y_array = -3*sigma:0.01:3*sigma;
K = 10;
N = 462;
color = [253, 190, 133;
    230, 85, 13;
    166, 54, 3]/256;
T = L/v;

I_tau1 = zeros(length(tau_array),1);
for m = 1:length(delta_array)
    delta = delta_array(m);
    
    CijPos = zeros(length(tau_array),1);
    for i = 1:length(tau_array)
        tau = tau_array(i);
        integrate_y = zeros(1, length(y_array));
        
        for k = -3:3
            integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau-delta-k*L, sigma, K);
        end
        
        
        CijPos(i) = sum(integrate_y)*0.01;
    end
    CijPos = CijPos/L;
    
    CijNeg = zeros(length(tau_array),1);
    for i = 1:length(tau_array)
        tau = tau_array(i);
        integrate_y = zeros(1, length(y_array));
        
        for k = -3:3
            integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau+delta-k*L, sigma, K);
        end
        
        CijNeg(i) = sum(integrate_y)*0.01;
    end
    CijNeg = CijNeg/L;
    
    I_tau1 = I_tau1 + power(CijPos-CijNeg,2);
end
I_tau1 = I_tau1*0.1/(L/2)*N*(N-1)/2;

I_tau1(1) = 0;

figure('Position', [200, 200, 600, 400]);
clf;

plot(tau_array, I_tau1, 'LineWidth', 4, 'Color', color(1,:)); hold on;
set(gca, 'FontSize', 18, 'Tickdir', 'out');
xlim([0, 1.5*T]);
xticks(0:10:50);
box off

I_tau2 = zeros(length(tau_array), 1);

D = D_array(2);
for m = 1:length(delta_array)
    delta = delta_array(m);
    
    CijPos = zeros(length(tau_array),1);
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
        CijPos(i) = sum(integrate_y)*0.01;
    end
    CijPos = CijPos/L;
    
    CijNeg = zeros(length(tau_array),1);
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
        CijNeg(i) = sum(integrate_y)*0.01;
    end
    CijNeg = CijNeg/L;
    
    I_tau2 = I_tau2 + power(CijPos-CijNeg,2);
end
I_tau2 = I_tau2*0.1/(L/2)*N*(N-1)/2;

I_tau2(1) = 0;

figure('Position', [200, 200, 600, 400]);
clf;

plot(tau_array, I_tau2, 'LineWidth', 4, 'Color', color(2,:)); hold on;
set(gca, 'FontSize', 18, 'Tickdir', 'out');
xlim([0, 1.5*T]);
ylim([0, 0.25]);
xticks(0:10:50);
box off

I_tau3 = zeros(length(tau_array), 1);

D = D_array(3);
for m = 1:length(delta_array)
    delta = delta_array(m);
    
    CijPos = zeros(length(tau_array),1);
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
        CijPos(i) = sum(integrate_y)*0.01;
    end
    CijPos = CijPos/L;
    
    CijNeg = zeros(length(tau_array),1);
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
        CijNeg(i) = sum(integrate_y)*0.01;
    end
    CijNeg = CijNeg/L;
    
    I_tau3 = I_tau3 + power(CijPos-CijNeg,2);
end
I_tau3 = I_tau3*0.1/(L/2)*N*(N-1)/2;

I_tau3(1) = 0;

figure('Position', [200, 200, 600, 400]);
clf;

h(1) = plot(tau_array, I_tau3, 'LineWidth', 4, 'Color', color(3,:)); hold on;

set(gca, 'FontSize', 18, 'Tickdir', 'out');
xlim([0, 1.5*T]);
xticks(0:10:50);
box off

function y = Gaussian(x, sigma, K)

y = 1/K / sqrt(2*pi)/sigma*exp(-x.*x/2/sigma/sigma);

end
