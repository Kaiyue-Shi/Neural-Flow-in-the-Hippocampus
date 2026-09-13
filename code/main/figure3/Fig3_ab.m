L = 4;
v = 0.1020;
sigma = 0.20; % Gaussian width in meter
tau_array = 0:(1/3):60;
centeri = 0;
centerj = [0.4, 1, 1.6];
K = 10;
y_array = -3*sigma:0.01:3*sigma;

figure('Position', [200, 200, 600, 250]);
clf;

ns = 3;
xxi = (centeri-ns*sigma):0.01:(centeri+ns*sigma);
xxj1 = (centerj(1)-ns*sigma):0.01:(centerj(1)+ns*sigma);
xxj2 = (centerj(2)-ns*sigma):0.01:(centerj(2)+ns*sigma);
xxj3 = (centerj(3)-ns*sigma):0.01:(centerj(3)+ns*sigma);

iField = Gaussian(xxi-centeri, sigma, K);
jField1 = Gaussian(xxj1-centerj(1), sigma, K);
jField2 = Gaussian(xxj2-centerj(2), sigma, K);
jField3 = Gaussian(xxj3-centerj(3), sigma, K);

icolor = [44, 127, 184]/256;
color = [246, 137, 109;
    184, 56, 116;
    85, 20, 118]/256;
jcolor1 = color(1,:);
jcolor2 = color(2,:);
jcolor3 = color(3,:);

plot(xxi, iField, 'LineWidth',3, 'Color', icolor); hold on;
patch([xxi, flip(xxi)], [linspace(0,0,length(xxi)), flip(iField)], icolor, 'FaceAlpha',0.2, 'LineStyle','none'); hold on;

plot(xxj1, jField1, 'LineWidth',3, 'Color', jcolor1); hold on;
patch([xxj1, flip(xxj1)], [linspace(0,0,length(xxj1)), flip(jField1)], jcolor1, 'FaceAlpha',0.2, 'LineStyle','none');

plot(xxj2, jField2, 'LineWidth',3, 'Color', jcolor2); hold on;
patch([xxj2, flip(xxj2)], [linspace(0,0,length(xxj2)), flip(jField2)], jcolor2, 'FaceAlpha',0.2, 'LineStyle','none');

plot(xxj3, jField3, 'LineWidth',3, 'Color', jcolor3); hold on;
patch([xxj3, flip(xxj3)], [linspace(0,0,length(xxj3)), flip(jField3)], jcolor3, 'FaceAlpha',0.2, 'LineStyle','none');

xxdash = linspace(centeri, centeri,20);
yydash = linspace(0,max(iField),20);
plot(xxdash, yydash, 'LineWidth',2,'LineStyle','--', 'Color', icolor); hold on;

xxdash1 = linspace(centerj(1), centerj(1),20);
yydash1 = linspace(0,max(jField1),20);
plot(xxdash1, yydash1, 'LineWidth',2,'LineStyle','--', 'Color', jcolor1); hold on;

xxdash2 = linspace(centerj(2), centerj(2), 20);
yydash = linspace(0,max(jField2),20);
plot(xxdash2, yydash, 'LineWidth',2,'LineStyle','--', 'Color', jcolor2); hold on;

xxdash3 = linspace(centerj(3), centerj(3),20);
yydash3 = linspace(0,max(jField3),20);
plot(xxdash3, yydash3, 'LineWidth',2,'LineStyle','--', 'Color', jcolor3); hold on;

set(gca, 'FontSize', 13, 'Tickdir', 'out');
xticks(-1:3);
yticks(0:0.1:0.3);
xlim([-1, 3]);
ylim([0, 0.3]);
box off

deltaij = centerj(1) - centeri;
CijPos1 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau-deltaij-k*L, sigma, K);
    end
    
    
    CijPos1(i) = sum(integrate_y)*0.01; % result after integrating over y
end
CijPos1 = CijPos1/L;

CijNeg1 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau+deltaij-k*L, sigma, K);
    end
    
    CijNeg1(i) = sum(integrate_y)*0.01;
end
CijNeg1 = CijNeg1/L;

deltaik = centerj(2) - centeri;
CijPos2 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau-deltaik-k*L, sigma, K);
    end
    
    
    CijPos2(i) = sum(integrate_y)*0.01;
end
CijPos2 = CijPos2/L;

CijNeg2 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau+deltaik-k*L, sigma, K);
    end
    
    CijNeg2(i) = sum(integrate_y)*0.01;
end
CijNeg2 = CijNeg2/L;

deltail = centerj(3) - centeri;
CijPos3 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau-deltail-k*L, sigma, K);
    end
    
    
    CijPos3(i) = sum(integrate_y)*0.01;
end
CijPos3 = CijPos3/L;

CijNeg3 = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau+deltail-k*L, sigma, K);
    end
    
    CijNeg3(i) = sum(integrate_y)*0.01;
end
CijNeg3 = CijNeg3/L;

figure('Position', [200, 200, 600, 250]);
clf;

T=L/v;

CijPos1(1) = 0;
CijNeg1(1) = 0;
CijPos2(1) = 0;
CijNeg2(1) = 0;
CijPos3(1) = 0;
CijNeg3(1) = 0;

color = [246, 137, 109;
    184, 56, 116;
    85, 20, 118]/256;
jcolor1 = color(1,:);
jcolor2 = color(2,:);
jcolor3 = color(3,:);

h1 = plot(tau_array, CijPos1-CijNeg1, 'LineWidth',3, 'Color', jcolor1); hold on;
h2 = plot(tau_array, CijPos2-CijNeg2, 'LineWidth',3, 'Color', jcolor2); hold on;
h3 = plot(tau_array, CijPos3-CijNeg3, 'LineWidth',3, 'Color', jcolor3); hold on;

lb = 0:60;
plot(lb, zeros(length(lb),1), 'LineWidth',2, 'Color', 'k'); hold on;

set(gca, 'FontSize', 13, 'Tickdir', 'out');
xticks(0:10:50);
xlim([0, 1.5*T]);
box off

function y = Gaussian(x,sigma, K)

y = 1/K/sqrt(2*pi)/sigma*exp(-x.*x/2/sigma/sigma);

end
