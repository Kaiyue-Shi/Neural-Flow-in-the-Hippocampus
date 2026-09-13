L = 4;
v0 = 0.1020;
v_array = [2/3*v0, v0, 4/3*v0];
sigma = 0.2; % Gaussian width in meter
tau_array = 0:(1/3):60;
delta_array = 0:0.01:L/2;
y_array = -3*sigma:0.01:3*sigma;
K = 10;
N = 462;
T = L/v0;

I_tau = zeros(length(tau_array),length(v_array));

for n = 1:length(v_array)
    v = v_array(n);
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
        
        I_tau(:,n) = I_tau(:,n) + power(CijPos-CijNeg,2);
    end
    I_tau(:,n) = I_tau(:,n) * (delta_array(2)-delta_array(1)) / (L/2) * N*(N-1)/2;
end

I_tau(1,:) = 0;

color = [186, 228, 179;
    90, 170, 112;
    0, 109, 44]/256;

figure('Position', [200, 200, 600, 400])
clf;

h(1) = plot(tau_array, I_tau(:,1), 'LineWidth', 4, 'Color', color(1,:)); hold on;
set(gca, 'FontSize', 18, 'Tickdir', 'out');
xlim([0, 1.5*T]);
xticks(0:10:50);
box off

figure('Position', [200, 200, 600, 400])
clf;

h(2) = plot(tau_array, I_tau(:,2), 'LineWidth', 4, 'Color', color(2,:)); hold on;
set(gca, 'FontSize', 18, 'Tickdir', 'out');
xlim([0, 1.5*T]);
xticks(0:10:50);
box off

figure('Position', [200, 200, 600, 400])
clf;

h(3) = plot(tau_array, I_tau(:,3), 'LineWidth', 4, 'Color', color(3,:)); hold on;

set(gca, 'FontSize', 18, 'Tickdir', 'out');
xlim([0, 1.5*T]);
xticks(0:10:50);
box off

function y = Gaussian(x, sigma, K)

y = 1/K/sqrt(2*pi)/sigma * exp(-x.*x/2/sigma/sigma);

end

