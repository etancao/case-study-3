wInv = 5;
wTrue = 1.3 * wInv;

disp('test')

nu = 0.1; %noise sample
lamD = 1; %lambda sample

X0 = make_phantom(64, 'shepp');
x0 = X0(:);

[P,Q,D] = makegeo(64,32);

Ainv = make_forward(P,Q,D,wInv);
Atrue = make_forward(P,Q,D,wtrue);

Asi = (Ainv'*Ainv)\Ainv' %phseudoinverse A

% Data generation and inversion
[y, v] = measure(Atrue, x0, nu);   % generate with true wider scanner
xhat = reg_recon(Ainv, y, lamD);    % reconstruct with the narrower scanner
error = norm(xhat - x0) / norm(x0c);

disp(v)
disp(error)
disp('test')