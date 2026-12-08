%%setup
%bench scanner:
[Pb, Qb, Db] = makegeo(16, 12);
X0 = make_phantom(16, 'shepp');
x0 = X0(:);
ws = 0.8;
wb = 2;
n = 16^2;

%%E1 - perfect data (bench)
%given nu=0, exact pseudoinverse
%---sharp bench scanner (w=2)---
As = make_forward(Pb, Qb, Db, ws);
ys = As * x0; %y = A*x0 (exact data)
Aps = (As'*As)\As'; %construct pseudoinverse of A
xhs = Aps * ys; %reconstruct x hat
Rs = Aps * As; %
rel_errs = norm(xhs-x0)/norm(x0); %relative error
maxRIs = max(abs(Rs-eye(n)), [], 'all'); %max {i,j} over |Rij-Iij|
fprintf("(E1) sharp(w=2): relative error = %.2e, max|R-I| = %.2e\n", rel_errs, maxRIs);

%---bench scanner (w=0.8)--- %reference comments above
Ab = make_forward(Pb, Qb, Db, wb);
yb = Ab * x0;
Apb = (Ab' * Ab) \ Ab';
xhb = Apb * yb;
Rb = Apb * Ab;
rel_errb = norm(xhb - x0) / norm(x0);
maxRIb = max(abs(Rb - eye(n)), [], 'all');
fprintf("(E1) blurry(w=0.8): relative error = %.2e, max|R-I| = %.2e\n", rel_errb, maxRIb);

%%E2 - noise and scattering (bench)


%%E3 - the penalty (bench, then clinical)



%%E4 - point-spread function atlas (clinical)