function y = Gaussian(x, sigma, K)

y = 1/K/sqrt(2*pi)/sigma*exp(-x.*x/2/sigma/sigma);

end