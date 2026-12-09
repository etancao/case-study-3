function [CR, sig, CNR] = dectability(A, lambda, delta, nu, bgmask, x0)

[m,n] = size(A);
p = sqrt(n);
