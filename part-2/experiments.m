%% setup
%bench scanner:
[Pb, Qb, Db] = makegeo(16, 12);
X0 = make_phantom(16, 'shepp');
x0 = X0(:);
ws = 0.8;
wb = 2;
n = 16^2;

%% E1 - perfect data (bench)
%---sharp bench scanner (w=0.8)---
As = make_forward(Pb, Qb, Db, ws);
ys = As * x0; %y = A*x0 (exact data)
Aps = (As'*As)\As'; %construct pseudoinverse of A
xhs = Aps * ys; %reconstruct x hat
Rs = Aps * As; %resolution matrix, pinv(A)*A
rel_errs = norm(xhs-x0)/norm(x0); %relative error
maxRIs = max(abs(Rs-eye(n)), [], 'all'); %max {i,j} over |Rij-Iij|
fprintf("(E1) sharp(w=2): relative error = %.2e, max|R-I| = %.2e\n", rel_errs, maxRIs);

%---blurry bench scanner (w=2)--- %reference comments above
Ab = make_forward(Pb, Qb, Db, wb);
yb = Ab * x0;
Apb = (Ab' * Ab) \ Ab';
xhb = Apb * yb;
Rb = Apb * Ab;
rel_errb = norm(xhb - x0) / norm(x0);
maxRIb = max(abs(Rb - eye(n)), [], 'all');
fprintf("(E1) blurry(w=0.8): relative error = %.2e, max|R-I| = %.2e\n", rel_errb, maxRIb);

%% E2 - noise and scattering (bench)
rng(0);%stdize runs
nus = [0.001 0.01 0.05]; %given values of nu
draws = 20; %number of draws
m = size(As, 1); %# of rows in A (entries)
y0s = As*x0; %sharp y
y0b = Ab*x0; %blurry y
normAps = norm(Aps,'fro'); %matrix norms of pinv(A) sharp
normApb = norm(Apb,'fro'); %matrix norms of pinv(A) blurry

%---sharp bench scanner (w=0.8)---
%construct zero matrix to store values
errs = zeros(1,3); %rel errors
Apvs = zeros(1,3); %norm of pinv(A)*v
rules = zeros(1,3); %benchmark
for k=1:3
    e = zeros(draws, 1); %rel errors
    av = zeros(draws, 1); %norm of pinv(A)*A 
    for d = 1:draws
        [y,v] = measure(As, x0, nus(k)); %generate noisy data
        xh = Aps*y; %reconstruct x hat w/ noisy measurements
        e(d) = norm(xh-x0)/norm(x0); %relative error value
        av(d) = norm(Aps*v); %size of noise error pinv(A)*v
    end
    errs(k) = mean(e); %mean relative error
    Apvs(k) = mean(av); %mean noise error
    rules(k) = nus(k)*norm(y0s)/sqrt(m)*normAps; %rms * norm(pinv(A))
end

%---blurry bench scanner (w=2)--- %reference comments above
errb = zeros(1,3);
Apvb = zeros(1,3);
ruleb = zeros(1,3);
for k=1:3
    e = zeros(draws,1);
    av = zeros(draws,1);
    for d=1:draws
        [y,v]= measure(Ab, x0, nus(k));
        xh = Apb*y;
        e(d) = norm(xh-x0)/norm(x0);
        av(d) = norm(Apb*v);
    end
    errb(k)=mean(e);
    Apvb(k)=mean(av);
    ruleb(k)= nus(k)*norm(y0b)/sqrt(m)*normApb;
end

%---tabulate data---
fprintf('\n(E2) ||pinv(A)||: sharp(w=0.8) = %.3g, blurry(w=2) = %.3g\n', normAps, normApb); %headers
fprintf('w      nu      mean relative error     error/nu        mean||pinv(A)*v||     rms(v)||pinv(A)||      ratio');
for k=1:3 %sharp scanner data
    fprintf('\n%.1f    %.3f    %.3e              %.3e      %.3e                 %.3e              %.3e', ...
        ws, nus(k), errs(k), errs(k)/nus(k), Apvs(k), rules(k), Apvs(k)/rules(k));
end
for k=1:3 %blurry scanner data
    fprintf('\n%.1f    %.3f    %.3e              %.3e      %.3e                 %.3e              %.3e', ...
        wb, nus(k), errb(k), errb(k)/nus(k), Apvb(k), ruleb(k), Apvb(k)/ruleb(k));
end
%---failed reconstruction---


%% E3 - the penalty (bench, then clinical)



%% E4 - point-spread function atlas (clinical)