%function shell
function A = make_forward(Q, P, D, w)
U = D-Q; %measurement direction matrix
c = sum(Q.*U, 2); %vector where row c_i = s_i*u_i
p = sqrt(size(P,1); %# of rows in P
u_sq = sum(U.^2,2); %matrix where row U_i is u_i^2 (denominator)
%use . for entry by entry operations

%compute tau
numerator_tau = (U*P.') - c; %(U dot P transpose, yields mx2 matrix) - c
denominator_tau = u_sq;
M_tau = numerator_tau ./ denominator_tau; 
    %bound entries
tau = min(1, max(0,M_tau)); %b/t [0,1]

%distance
dist = 

end


%measurement
function [y, v] = measure(A, x, nu)

end

%check on bench scanner w/ w = 0.8 px, norm(A - Aref.A,fro') is < 10^-8