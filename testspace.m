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


A = make_foward();
c = norm(A-Aref.A, 'fro');
%confirm  norm(A-Aref.A, 'fro') <10^-8