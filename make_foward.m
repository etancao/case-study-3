%function shell
function A = make_forward(Q, P, D, w)
U = D-Q; %measurement direction matrix
u_sq = 
c = sum(Q.*U, 2); %matrix of s*u
p = sqrt(size(P,1); %# of rows in P



end


%measurement
function [y, v] = measure(A, x, nu)

end

%check on bench scanner w/ w = 0.8 px, norm(A - Aref.A,fro') is < 10^-8