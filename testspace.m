%Part B.2 check - Bench scanner w/ make_forward() & measure().
%given values for bench, let w=0.8
w = 0.8; p = 16; q = 12;
n = 256; m = 864;

%create grids for values j, i;
jGrid = 1:p;
iGrid = 1:p;
[j, i] = meshgrid(jGrid, iGrid);
%create px2 matrix P for pixel centers
P = [ j(:)-0.5, 1 - (i(:)-0.5)];

%construct Q, D, referencing figures in A&B. 
%i.e. split square into 8ths, 
t = ((1:q)' -.5)/q; %(-0.5 centers), dividing by q normalizes values
ones = ones(q,1); zeros = zeros(q,1);


%choose values for pair s_i and d_i


%final check
load("Aref.mat");

A = make_foward();
%confirm  norm(A-Aref.A, 'fro') <10^-8
c = norm(A-Aref.A, 'fro');