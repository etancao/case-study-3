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
%---failed reconstruction--- let nu = 0.01
nu = 0.01;
[ys1, ~] = measure(As, x0, nu);
[yb1, ~] = measure(Ab, x0, nu);
figure;
subplot(1,3,1); imagesc(X0); %original image
axis image; colorbar; title('true x');
subplot(1,3,2); imagesc(reshape(Aps*ys1,16,16)); 
axis image; colorbar; title('sharp reconstruction');
subplot(1,3,3); imagesc(reshape(Apb*yb1,16,16));
axis image; colorbar; title('blurry reconstruction');
sgtitle('(E2) reconstruction w/ pseudoinverse of A given 1% noise');

%% E3 - the penalty (bench, then clinical)
rng(1); %repeatable/std
lams = 10^(-3:3); %values to sweep
nlams = numel(lams);
nu = 0.01;
ndraw = 5;
%---clinical scanner + phantom setup---
[Pc, Qc, Dc] = makegeo(64, 32);
X0c = make_phantom(64, 'shepp'); 
x0c = X0c(:);

%---sharp bench scanner---
[m,n] = size(As);
y0 = As*x0;
V = zeros(m,nd); %create zero matrix to store noise values
for k=1:ndraw
    [~, V(:,k)]= measure(As, x0, nu);
end
G = As'*As; %square nxn matrix,
B = As'*[y0 V]; rhs; %data + noise

err_bs = zeros(1,nlams); %error
blur_bs = zeros(1,nlams); %blur
noise_bs = zeros(1,nlams); %noise
res_bs = zeros(1,nlams); %residual
xh_bs = zeros(1,nlams); %reconstruction draw, 1 column for every lambda

for k = 1:nlams
    X = (G+ lams(k)*eye(n))\B;
    xb = X(:, 1);
    Xv = X(:, 2:end);
    Xh = xb + Xv;
    err_bs(k) = mean(sqrt(sum((Xh-x0).^2,1))) / norm(x0); %
    blur_bs(k) = sqrt(sum((xb-x0).^2,1));
    noise_bs(k) = mean(sqrt(sum(Xv.^2,1)));
    res_bs(k) = mean(sqrt(sum((As*Xh - (y0+V)).^2,1)));
    xh_bs(:,k) = Xh(:,1);
end

nv_bs = mean(sqrt(sum(V.^2,1)));
[~,kb_bs] = min(err_bs); %lambda that gave smallest error
kr_bs = find(res_bs <= nv_bs, 1, 'last');
fprintf("(E3) bench sharp: best lambda = %g (error %.3f), residual rule lambda = %g (error %.3f)\n", ...
    lams(kb_bs), err_bs(kb_bs), lams(Kr_bs), err_bs(kr_bs));
% plotting
figure;
%subplot()

%---clinical scanner sharp (w=0.75)----
Acs = make_forward(Pc, Qc, Dc, 0.75);
Acs(Acs < 1e-6) = 0;
Acs = sparse(Acs);
y0 = Acs * x0c;
[m,n] = size(Acs);
V = zeros(m, ndraw);
for k=1:ndraw
    [~, V(:,k)] = measure(Acs, x0c, nu);
end
G = full( Acs' * Acs);
B = Acs' * [y0, V];

err_cs = zeros(1, nlams);
blur_cs = zeros(1, nlams);
noise_cs = zeros(1, nlams);
res_cs = zeros(1, nlams);
xh_cs = zeros(1, nlams);
for k= 1:nlams
    X = (G+ lams(k)*eye(n))\B;
    xb = X(:,1); 
    Xv = X(:, 2:end);
    Xh = xb+Xv;
    err_cs(k) = mean(sqrt(sum((Kh-x0c).^2,1)))/norm(x0c);
    blur_cs(k) = sqrt(sum((xb-x0c).^2,1));
    noise_cs(k) = mean(sqqrt(sum(xv.^2,1)));
    res_cs(k) = mean(sqrt(sum((Acs*Hx - (y0+V)).^2,1)));
    xh_cs(:,k)= Xh(:,1);
end
nv_cs = mean(sqrt(sum(V.^2,1)));
[~, kb_cs] = min(err_cs);
kr_cs = find(res_cs <= nv_cs, 1, 'last');
fprintf("(E3) clinical sharp: best lambda = %g (error %.3f), residual rule lambda = %g (error %.3f)\n", ...
    lams(kb_cs), err_cs(kb_cs), lams(kr_cs), err_cs(kr_cs));

% plot 



%---clinical, blurry (w=3)--- %reference code above 

%% E4 - point-spread function atlas (clinical)