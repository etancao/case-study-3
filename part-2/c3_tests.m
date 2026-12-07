%C.3 tests
%setup; (bench scanner, sharp w = 2)
[Pb, Qb, Db] = makegeo(16,12);
A = make_forward(Pb, Qb, Db, 0.8); %build bench scanner 
[m,n] = size(A); %dimensions of A
X0 = make_phantom(16, 'shepp'); %phantom with p=16
x0 = X0(:); %stack matrix into column vector

%% (A) bench, tiny lambda: agrees with own ((A'A^_-1)(A'y) and pinv(A)*y
lama = 1e-10; %super small lambda
y = A*x0; %exact

xreg = reg_recon(A, y, lama); %function
xown = (A'*A)\(A'*y); % 
xpinv = pinv(A)*y; %

fprintf('reg_recon() vs own: %.1e\nvs pinv: %.1e\n',norm(xreg-xown)/norm(xown), norm(xreg-xpinv)/norm(xpinv));


%% (B) both forms agree;
lamb = 1; 
%form 1 (nxn)
xn = (A'*A +(lamb * speye(n)))\(A' * y);
%form 2 (mxm)
xm = A'*((A*A'+(lamb * speye(m)))\y);

fprintf('n vs m: %.1e\n', norm(xn-xm)/norm(xn));
%<1e-12 -> neglibible
%% (C) reg_recon(A, A(:,j), lambda) equals col j of R formed explicitly (bench)
lamc = 1; j = 120; %given values, let j be middle (w/ i=j=8, 8+(7)(16))
R = (A'*A + (lamc*speye(n)))\(A'*A);
ptsf = reg_recon(A, A(:,j), lamc);

fprintf('j = %3d: Point Spread Function(reg_recon() vs R(:,j)): %.1e\n', j, norm(ptsf - R(:,j)));
%% (D) checkpoint answers
A = [1 0 1 0;
    0 1 0 1;
    1 1 0 1];

%% (E) time pseudoinverse against reg_recon @p=32 and explain why we don't use pin at p=64


