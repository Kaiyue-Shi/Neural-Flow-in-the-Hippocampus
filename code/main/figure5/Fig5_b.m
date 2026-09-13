L = 4;
v = 0.1020;
sigma_array = [0.02, 0.07, 0.15];
D = 0.0058;
tau_array = 0:0.3:60;
delta_array = 0:0.1:L/2;
K = 10;
N = 462;
T = L/v;

I_tau = zeros(length(tau_array),length(sigma_array));

for n = 1:length(sigma_array)
    sigma = sigma_array(n);
    y_array = -3*sigma:0.01:3*sigma;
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
                    integrate_l = integrate_l + Gaussian(l_array-v*tau, sigma_D, 1) .* Gaussian(l_array+y+delta-k*L, sigma, K);
                end
                result_l = sum(integrate_l) * (l_array(2)-l_array(1));
                integrate_y(j) = Gaussian(y, sigma, K)*result_l;
            end
            CijNeg(i) = sum(integrate_y)*0.01;
        end
        CijNeg = CijNeg/L;
        
        I_tau(:,n) = I_tau(:,n) + power(CijPos-CijNeg,2);
    end
    I_tau(:,n) = I_tau(:,n)*0.1/(L/2)*N*(N-1)/2;
end

figure('Position', [200, 200, 600, 500]);
clf;

I_tau(1,:) = 0;

color = [8, 81, 156;
    49, 130, 189;
    115, 194, 205]/256;

for i = 1:length(sigma_array)
    plot(tau_array, I_tau(:,i), 'LineWidth', 4, 'Color', color(i,:)); hold on;
end

set(gca, 'FontSize', 15, 'Tickdir', 'out');
ylim([0, 0.6]);

box off

function y = Gaussian(x, sigma, K)

y = 1/K / sqrt(2*pi)/sigma*exp(-x.*x/2/sigma/sigma);

end
