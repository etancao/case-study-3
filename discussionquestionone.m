wInv = 5;
wTrue = 1.3 * wInv;

nu = 0.1; %noise sample
lamD = 1; %lambda sample

X0 = make_phantom(64, 'shepp');
x0 = X0(:);

[P,Q,D] = makegeo(64,32);

Ainv = make_scanner(P,Q,D,wInv);
Atrue = make_forward(P,Q,D,wtrue);

% Data generation and inversion
[y, n] = measure(Atrue, x0, nu);   % generate with true wider scanner
xhat = reg_recon(Ainv, y, lamD);    % reconstruct with the narrower scanner
reeRROR = norm(xhat - x0c) / norm(x0c);
