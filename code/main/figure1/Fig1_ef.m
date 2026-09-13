L = 4;
v = 0.1020;
sigma = 0.2; % Gaussian width in meter
tau_array = 0:(1/3):60;

centeri = 0.5;
centerj = 1.5;
centerk = 2.5;
centerl = 3.5;

deltaij = centerj - centeri;
deltaik = centerk - centeri;
deltail = centerl - centeri;

y_array = -3*sigma:0.01:3*sigma;

K = 10;

figure('Position', [200, 200, 600, 200]);
clf;

centeri = 0.5;
centerj = 1.5;
centerk = 2.5;
centerl = 3.5;

n = 2.6;

xxi = (centeri-n*sigma):0.01:(centeri+n*sigma);
xxj = (centerj-n*sigma):0.01:(centerj+n*sigma);
xxk = (centerk-n*sigma):0.01:(centerk+n*sigma);
xxl = (centerl-n*sigma):0.01:(centerl+n*sigma);

iField = Gaussian(xxi-centeri, sigma, K);
jField = Gaussian(xxj-centerj, sigma, K);
kField = Gaussian(xxk-centerk, sigma, K);
lField = Gaussian(xxl-centerl, sigma, K);

color_A=[68, 4, 90;
    65, 62, 133;
    48, 104, 141;
    31, 146, 139;
    53, 183, 119;
    145, 213, 66;
    248, 230, 32;
    253, 249, 105;
    255, 255, 178]/255;
nColors=256;
newmap_A=interp1(1:size(color_A,1),color_A,linspace(1,size(color_A,1),nColors),"linear");

color = [newmap_A(20,:);
    newmap_A(70,:);
    newmap_A(120,:);
    newmap_A(200,:)];

color(2,:) = [66, 138, 201]/256;
color(4,:) = [217, 95, 14]/256;

h1 = plot(xxi, iField, 'LineWidth',3, 'Color', color(1,:)); hold on;
patch([xxi, flip(xxi)], [linspace(0,0,length(xxi)), flip(iField)], color(1,:), 'FaceAlpha',0.2, 'LineStyle','none'); hold on;

h2 = plot(xxj, jField, 'LineWidth',3, 'Color', color(2,:)); hold on;
patch([xxj, flip(xxj)], [linspace(0,0,length(xxj)), flip(jField)], color(2,:), 'FaceAlpha',0.2, 'LineStyle','none');

h3 = plot(xxk, kField, 'LineWidth',3, 'Color', color(3,:)); hold on;
patch([xxk, flip(xxk)], [linspace(0,0,length(xxk)), flip(kField)], color(3,:), 'FaceAlpha',0.2, 'LineStyle','none'); hold on;

h4 = plot(xxl, lField, 'LineWidth',3, 'Color', color(4,:)); hold on;
patch([xxl, flip(xxl)], [linspace(0,0,length(xxl)), flip(lField)], color(4,:), 'FaceAlpha',0.2, 'LineStyle','none'); hold on;

xxdash1 = linspace(centeri, centeri,20);
yydash1 = linspace(0,max(iField),20);
plot(xxdash1, yydash1, 'LineWidth',2,'LineStyle','--', 'Color', color(1,:)); hold on;

xxdash2 = linspace(centerj, centerj,20);
yydash2 = linspace(0,max(jField),20);
plot(xxdash2, yydash2, 'LineWidth',2,'LineStyle','--', 'Color', color(2,:)); hold on;

xxdash3 = linspace(centerk, centerk,20);
yydash3 = linspace(0,max(kField),20);
plot(xxdash3, yydash3, 'LineWidth',2,'LineStyle','--', 'Color', color(3,:)); hold on;

xxdash4 = linspace(centerl, centerl,20);
yydash4 = linspace(0,max(lField),20);
plot(xxdash4, yydash4, 'LineWidth',2,'LineStyle','--', 'Color', color(4,:)); hold on;

xlim([0, 4]);
ylim([0, 0.4]);

xticks(0.5:1:3.5);
yticks(0:0.2:0.4);
xticklabels({'0', '1', '2', '3'});

set(gca, 'FontSize', 15, 'Tickdir', 'out');
box off

CijPos = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau-deltaij-k*L, sigma, K);
    end
    
    
    CijPos(i) = sum(integrate_y)*0.01; % result after integrate over y
end
CijPos = CijPos/L;

CijNeg = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau+deltaij-k*L, sigma, K);
    end
    
    CijNeg(i) = sum(integrate_y)*0.01; % result after integrate over y
end
CijNeg = CijNeg/L;



CikPos = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau-deltaik-k*L, sigma, K);
    end
    
    
    CikPos(i) = sum(integrate_y)*0.01; % result after integrate over y
end
CikPos = CikPos/L;

CikNeg = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau+deltaik-k*L, sigma, K);
    end
    
    CikNeg(i) = sum(integrate_y)*0.01; % result after integrate over y
end
CikNeg = CikNeg/L;



CilPos = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau-deltail-k*L, sigma, K);
    end
    
    
    CilPos(i) = sum(integrate_y)*0.01; % result after integrate over y
end
CilPos = CilPos/L;

CilNeg = zeros(length(tau_array),1);
for i = 1:length(tau_array)
    tau = tau_array(i);
    integrate_y = zeros(1, length(y_array));
    
    for k = -3:3
        integrate_y = integrate_y + Gaussian(y_array, sigma, K).*Gaussian(y_array+v*tau+deltail-k*L, sigma, K);
    end
    
    CilNeg(i) = sum(integrate_y)*0.01; % result after integrate over y
end
CilNeg = CilNeg/L;

figure('Position', [200, 200, 600, 200]);
clf;


CijPos(1) = 0;
CijNeg(1) = 0;
CikPos(1) = 0;
CikNeg(1) = 0;
CilPos(1) = 0;
CilNeg(1) = 0;

deltaij = 0.5;
deltaik = 1;
deltail = 1.5;

h1 = plot(tau_array, CijPos-CijNeg, 'LineWidth',3,'Color', color(2,:)); hold on;
h2 = plot(tau_array, CikPos-CikNeg, 'LineWidth',3,'Color', color(3,:)); hold on;
h3 = plot(tau_array, CilPos-CilNeg, 'LineWidth',3,'Color', color(4,:)); hold on;

xlim([0, 40]);
xticks(0:10:40);
xticklabels({'0', '0.25', '0.5', '0.75', '1'});
set(gca, 'FontSize', 15, 'TickDir', 'out');
box off

function y = Gaussian(x, sigma, K)

y = 1/K / sqrt(2*pi)/sigma * exp(-x.*x/2/sigma/sigma);

end
