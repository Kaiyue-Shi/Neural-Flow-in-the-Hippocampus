function [Time, Position] = genDiffusiveTraj(v, D, len)

% generate mouse trajectory with constant drift v and diffusion D

% v: scalar, drift velocity in m/s
% D: scalar, diffusion coefficient in m^2/s
% len: scalar, bin number in trajectory

% Time: (1, len), in unit of s
% Position: (1, len), in unit of m

dt = 1/30;
L = 4;

Time = 0:dt:(len-1)*dt;

% dW ~ N(0, sqrt(2*D*dt))
dW = sqrt(2*D*dt) * [0, randn(1, len-1)];  % (1,len)
diffusion = cumsum(dW); % (1,len)

Position = v*Time + diffusion; % (1,len)

Position = mod(Position, L);

end