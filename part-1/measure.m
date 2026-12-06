
%measure - simulate scanner, check for output y(measurement) and v(noise)
function [y, v] = measure(A, x, nu)

x = x(:); %check step to confirm  x is a column vector
m = size(A,1); %m is dimension of scanner (# of measurements (rows))
y0 = A*x; %measurement without noise (
v = nu*norm(y0)/sqrt(m)*randn(m,1); %noise formula given in part B.1, with y0 = Ax
y = (A*x)+ v; %accounting for noise
end

%check on bench scanner w/ w = 0.8 px, norm(A - Aref.A,fro') is < 10^-8
