%function shell 
function A = make_forward(P, Q, D, w)
U = D-Q; %measurement direction matrix
c = sum(Q.*U, 2); %vector where row c_i = s_i*u_i
p = sqrt(size(P,1)); %# of pixels per side, size P gives p^2.
u_sq = sum(U.^2,2); %matrix where row norm(u_i)^2 (denominator)
%use . for entry by entry operations

%compute tau
numerator_tau = (U*P.') - c; %(U dot P transpose, yields mxn matrix) - c
denominator_tau = u_sq;
M_tau = numerator_tau ./ denominator_tau; 
    %bound entries
tau = min(1, max(0,M_tau)); %b/t [0,1]

%distance from centers
%x component:
vx = Q(:,1) + (tau.*U(:,1));
%y component:
vy = Q(:,2) + (tau.*U(:,2));
%distance from pixel center values
dist_x = P(:,1).' - vx; %P transpose
dist_y = P(:,2).' - vy; %P transpose
dist_sq = dist_x.^2 + dist_y.^2;

wn = w/p; %normalize pixel value to unit square

A = exp(-dist_sq/ (2*wn^2)); %construct final matrix A
end
