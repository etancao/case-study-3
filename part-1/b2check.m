%Part B.2 check - Bench scanner w/ make_forward() & measure().
%given values for bench, let w=0.8
w = 0.8; p = 16; q = 12;
n = 256; m = 864;

%Let the below be a function for creating positions of detectors, matrices
%Q, D, P. --- function file creategeo.m

%create grids for values j, i;
jGrid = 1:p;
iGrid = 1:p;
[jj, ii] = meshgrid(jGrid, iGrid);
%create px2 matrix P for pixel centers
P = [(jj(:)-0.5)/p, 1 - ((ii(:)-0.5)/p)];

%construct Q, D, referencing figures in A&B. 
%divide sides of sq into increments
t = ((1:q)' -.5)/q; %(-0.5 centers), dividing by q normalizes values, positions along a side of sq
o = ones(q,1); z = zeros(q,1); %qx1 vectors
t_rev = t(end:-1:1); %t with entry order reversed (for when we want to traverse in  other direction)
%matrix of locations for detectors (x,y coords along clockwise around sq)
dpos = [t o;
        o t_rev;
        t_rev z;
        z t];
side = [1*o; 2*o; 3*o; 4*o]; %determine which side detector lies on for pairing
    %1 - top, 2 - right, 3 - bottom, 4 - left

%choose values for pair s_i and d_i
pairs = nchoosek(1:4*q,2); %all possible pairs
pairs = pairs(side(pairs(:,1)) ~= side(pairs(:,2)),:); %no pairs on the same side
%let all values s_i = Q be first entry in pairs matrix, all d_i = D be 2nd entry
%put pairs onto detector position matrix
Q = dpos(pairs(:,1),:);
D = dpos(pairs(:,2),:);

%final check
load("Aref.mat");
A = make_forward(P,Q,D,w);
%confirm  norm(A-Aref.A, 'fro') <10^-8
err = norm(A-Aref.A, 'fro');
fprintf('size(A) = %d x %d, norm(A - Aref.A,''fro'') = %.2e\n', size(A,1), size(A,2), err);
%size is correct, error is far below threshold.
