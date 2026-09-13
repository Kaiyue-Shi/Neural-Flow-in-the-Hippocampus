function [Time, Position] = genUniformTraj(v, len)

% generate mouse trajectory with constant v

% v: scalar, mouse velocity in m/s
% len: scalar, bin number in trajectory

% Time: (1, len), in unit of s
% Position: (1,len), in unit of m

dt = 1/30;
L = 4;

Time = 0:dt:(len-1)*dt;
Position = mod(v*Time, L);

end