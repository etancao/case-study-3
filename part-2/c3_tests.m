%C.3 tests
%setup; (bench scanner, sharp w = 2)
[Pb, Qb, Db] = makegeo(16,12);
A = make_foward(Pb, Qb, Db, 0.8); 
[m,n] = size(A);
X0 = make_phantom(16, 'shepp');
x0 = X0(:);
%% (A) bench, tiny lambda: agrees with own ((A'A^_-1)(A'y) and pinv(A)*y
lam = 1e-10; %super small lambda
y = A*x0; %exact
xreg = reg_recon(A, y, lam);
xown = (A'*A)\(A'*y);
pinvA = pinv(A)*y;

fprintf('reg_recon() vs own: %.1e vs pinv: %.1e]n',norm(x_reg-x_own)/norm(x_own), norm(x_reg-x_pinv)/norm(x_pinv));


%% (B) both forms agree;

%% (C) reg_recon(A, A(:,j), lambda) equals col j of R formed explicitly (bench)

%% (D) checkpoint answers

%% (E) time pinv against reg_recon @p=32 and explain why we don't use pin at p=64
