addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "functions"));
addpath(fullfile(fileparts(mfilename('fullpath')), "..", "..", "data"));
load("Traj.mat");
isCut = 1;

%% Velocity Distribution

index = 0.1:0.1:4;
vel_mean = zeros(length(index),1);
% first bin
vel_ind = find(JG.Position>0 & JG.Position<=0.1);
vel_ind = vel_ind(vel_ind>1);
vel_dis = JG.Position(vel_ind) - JG.Position(vel_ind-1);
cir = find(vel_dis<-3);
vel_dis(cir) = vel_dis(cir) + 4;
vel_dis = vel_dis*30;
vel_mean(1) = mean(vel_dis);
% other bins
for i = 2:length(index)
    vel_ind = find(JG.Position>(index(i)-0.1) & JG.Position<=index(i));
    vel_dis = (JG.Position(vel_ind) - JG.Position(vel_ind-1))*30;
    vel_mean(i) = mean(vel_dis);
end

figure('Position', [200, 200, 600, 400])
clf;

plot(index, vel_mean, '-*', 'LineWidth', 2, 'Color', [28, 144, 153]/256); hold on;
plot(index, linspace(0.05, 0.05, length(index)), '--', 'LineWidth', 2, 'Color', [150, 150, 150]/256);
ylim([0, 0.3]);
xlabel('Position on the track (m)', 'FontSize', 16);
ylabel('Mean velocity in the bin (m/s)', 'FontSize', 16);
set(gca, 'FontSize', 16);
legend

%% Cut

mini = 3.6;
maxi = 3.9;
cut1 = JG.Position(JG.Position<mini | JG.Position>maxi);
ind = find(cut1>maxi);
cut2 = zeros(length(cut1),1);
for i = 1:length(cut2)
    if cut1(i)>maxi
        cut2(i) = cut1(i) - (maxi-mini);
    else
        cut2(i) = cut1(i);
    end
end
time = 1/30:1/30:(1/30*length(cut2));

figure('Position', [200, 200, 600, 400])
clf;

plot(JG.Time(1:length(cut2)), JG.Position(1:length(cut2)), 'LineWidth', 2, 'Color', [65, 182, 196]/256); hold on;
plot(time, cut2, 'LineWidth', 2);
xlim([0, 240]);
set(gca, 'FontSize', 16);
% add those two if want to see not cutting reward zone results
if ~isCut
    cut2 = JG.Position;
    time = 1/30:1/30:(1/30*length(cut2));
end

cut_expand = zeros(length(cut2), 1);
circle = 0;
for i = 1:(length(cut2)-1)
    cut_expand(i) = circle*(4-maxi+mini) + cut2(i);
    if cut2(i)>=mini && cut2(i+1)<0.1
        circle = circle + 1;
    end  
end
cut_expand(end) = circle*(4-maxi+mini) + cut2(end);

%% v and D

max_delta = 120;
min_delta = 1;
m = zeros(max_delta - min_delta + 1, 1);
n = zeros(max_delta - min_delta + 1, 1);
for delta = min_delta:max_delta
    distribution = cut_expand((delta+1):end) - cut_expand(1:(end-delta));
    m(delta - min_delta + 1) = mean(distribution);
    n(delta - min_delta + 1) = var(distribution);
end

tau = (min_delta:max_delta)'/30;
v = mean(m./tau)
D = mean(n./tau/2)
