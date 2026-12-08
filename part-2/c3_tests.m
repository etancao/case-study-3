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

fprintf('(i) reg_recon() vs own: %.1e\nvs pinv: %.1e\n',norm(xreg-xown)/norm(xown), norm(xreg-xpinv)/norm(xpinv));


%% (B) both forms agree;
lamb = 1; 
%form 1 (nxn)
xn = (A'*A +(lamb * speye(n)))\(A' * y);
%form 2 (mxm)
xm = A'*((A*A'+(lamb * speye(m)))\y);

fprintf('(ii) n vs m: %.1e\n', norm(xn-xm)/norm(xn));
%<1e-12 -> neglibible
%% (C) reg_recon(A, A(:,j), lambda) equals col j of R formed explicitly (bench)
lamc = 1; j = 120; %given values, let j be middle (w/ i=j=8, 8+(7)(16))
R = (A'*A + (lamc*speye(n)))\(A'*A);
ptsf = reg_recon(A, A(:,j), lamc);

fprintf('(iii) j = %3d: Point Spread Function(reg_recon() vs R(:,j)): %.1e\n', j, norm(ptsf - R(:,j)));
%% (D) checkpoint answers
Ac = [1 0 1 0;
    0 1 0 1;
    1 1 0 0];
g = [1; -1; -1; 1];
Ad = [1 -1 2;
    -1 1 2;
    3 1 -2
    1 3 -2]/4;
xh = Ad*Ac(:,1);
xl = reg_recon(Ac, Ac(:,1), 1);

%disp(Ac*g); %check (b) - should return 3x1 0-vector
%disp(Ac*Ad); %check (c) - should return 3*I
%disp(Ad*Ac); %check (c) - should not be 4*I
%disp(xh'*g); %check (d) - should return 0

%comparing to pinv
fprintf('(iv) residual: A^dagger %.3f, lambda = 1 %.3f\n', norm(Ac*xh - Ac(:,1)), norm(Ac*xl - Ac(:,1)));
fprintf('(iv) norm: A^dagger %.3f, lambda = 1 %.3f\n', norm(xh), norm(xl));
%% (E) time pseudoinverse against reg_recon @p=32 and explain why we don't use pin at p=64
[P32, Q32, D32] = makegeo(32, 16);
A32 = make_forward(P32, Q32, D32, 0.8); %blurry w
y32 = A32 * rand(size(A32, 2), 1);
tic;
xP = pinv(A32)*y32;
t_pinv = toc;
tic;
xR = reg_recon(A32, y32, 1e-6);
t_reg = toc;
fprintf('(v) pinv: %.3f s \nreg_recon(): %.3f s (%.1fx)\n', t_pinv, t_reg, t_pinv/t_reg);
