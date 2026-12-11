clc;

%Establishing w:
wTrue = 0.75;
wInv = 1.3 * wTrue;

nu = 0.1; %noise sample

%initializing x:
X0 = make_phantom(64, 'shepp');
x0 = X0(:);

%Initializing scanners:
[P,Q,D] = makegeo(64,32);

Ainv = make_forward(P,Q,D,wInv);
Atrue = make_forward(P,Q,D,wTrue);

Asi = (Atrue'*Atrue)\Atrue'; %pseudoinverse A (actual w)
AsiH = (Ainv'*Ainv)\Ainv'; %pseudoinverse A (higher w)

%Initializing noise:
v = 0.01;

[y,v] = measure(Atrue,x0,v);

xhat = Asi * y;
xhatH = AsiH * y;

errorNormal = norm(xhat - x0) / norm(x0);
errorHigher = norm(xhatH - x0) / norm(x0);

%[CR,sig,CNR] = dectability(Asi, 1, delta, nu, bgmask);

fprintf("Error (Same Inverted Scanner): " + errorNormal)
disp(' ')
fprintf("Error (Blurry Inverted Scanner): " + errorHigher)
disp(' ')

%{
lambda = 1; %lambda sample

cen = [(45-0.5)/64, 1-(45-0.5)/64]; % pixel center
X1c = add_anomaly(X0c, cen, 3, 0.1);
x1c = X1c(:);
delta = x1c - x0c; %anomaly

%background region, typical noise away from anomaly, choose (48, 22)
cenbg = [(22-0.5)/64, 1-(48-0.5)/64];
bgmask = add_anomaly(zeros(64), cenbg, 5, 1) > 0;

nu = 0.01;

[CR, sig, CNR] = dectability(Atrue, lambda, delta, nu, bgmask)
%}