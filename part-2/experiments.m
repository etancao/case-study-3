%% setup
%bench scanner:
[Pb, Qb, Db] = makegeo(16, 12);
X0 = make_phantom(16, 'shepp');
x0 = X0(:);
ws = 0.8; wb = 2; n = 16^2;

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
lams = 10.^(-3:3); %lambda values to sweet
nlams = numel(lams); %number of lambdas
nu = 0.01; %noise level, let be 1%
ndraw = 5; %noise draws per lambda

%---clinical scanner + phantom setup---
[Pc, Qc, Dc] = makegeo(64, 32); %clinical geometry w/  p=64, q=32
X0c = make_phantom(64, 'shepp'); %make phantom
x0c = X0c(:); %stack image into x vector

%---sharp bench scanner---
[m,n] = size(As); %dimensions of scanner A, m=864 n=256
y0 = As*x0; %exact data

V = zeros(m,ndraw); %let each column of V store one noise vector
for k=1:ndraw
    [~, V(:,k)]= measure(As, x0, nu); %only keep output v, store as kth col
end

G = As'*As; %square nxn matrix, A'A 
B = As'*[y0 V];  %matrix w/ column 1 as A'y0, and columns 2:end as A'v for each noise

%storage vectors & matrices
err_bs = zeros(1,nlams); %mean relative error
blur_bs = zeros(1,nlams); %blur error
noise_bs = zeros(1,nlams); %mean noise error
res_bs = zeros(1,nlams); %mean residual
xh_bs = zeros(n,nlams); %reconstruct for plotting

for k = 1:nlams

    X = (G+ lams(k)*eye(n))\B; 
    xb = X(:, 1); %pinv(A_lambda) y0 -> exact data
    Xv = X(:, 2:end); %pinv(A_lambda) v -> noisy data 
    Xh = xb + Xv; %full reconstruction w/ pinv(A_lamda)(y0+v)

    %taking norms of columns
    err_bs(k) = mean(sqrt(sum((Xh-x0).^2,1))) / norm(x0); %real relative error (true image)
    blur_bs(k) = sqrt(sum((xb-x0).^2,1)); % error w/ exact data x0
    noise_bs(k) = mean(sqrt(sum(Xv.^2,1))); %error w/ noisy data Xv
    res_bs(k) = mean(sqrt(sum((As*Xh - (y0+V)).^2,1))); %residual error / checking for fit
    xh_bs(:,k) = Xh(:,1); %save one image
end

%choose value of lambda
nv_bs = mean(sqrt(sum(V.^2,1))); %mean size of noise v
[~,kb_bs] = min(err_bs); %index of lambda that returns smallest error
kr_bs = find(res_bs <= nv_bs, 1, 'last'); %index of greatest lambda w/ residual less than norm(v)
fprintf("\n(E3) Bench, Sharp: best lambda = %g (error %.3f), residual rule lambda = %g (error %.3f)\n", ...
    lams(kb_bs), err_bs(kb_bs), lams(kr_bs), err_bs(kr_bs));

% bench, sharp: visualization
figure;
% (a) plot error against lambda
subplot(1,2,1); 
semilogx(lams, err_bs, 'o-'); %log on the x-axis (lambda scales)
xticks(lams) %ticks on x axis for values lambda
grid on
xlabel('\lambda'); 
ylabel('relative error');
title('error vs \lambda (avg of 5 draws)');

% (b) plot blur and noise against lambda
subplot(1,2,2);
loglog(lams, blur_bs, 'o-', lams, noise_bs, 's-'); %log-log axes because of span of valiues
grid on;
xticks(lams);
legend('blur ||A_\lambda^\dagger y_0 - x||', 'noise ||A_\lambda^\dagger v||', 'location', 'southoutside');
xlabel('\lambda');
ylabel('error size');
title('blur and noise');

sgtitle('(E3) Bench Sharp: Error Plots');

% (c) 3 reconstructions for lambda (too small, about right, too large)
show = [1, kb_bs, nlams]; %index of 3 lambda
labl = {'too small', 'about right', 'too large'}; %labels
figure;
for d=1:3
    subplot(1,3,d);
    imagesc(reshape(xh_bs(:, show(d)), 16, 16));
    axis image;
    colorbar;
    title(sprintf('%s: \\lambda = %g', labl{d}, lams(show(d))));
end
colormap gray;
sgtitle('(E3) Bench, Sharp: Reconstructions for Different Lambda');

%---clinical scanner sharp (w=0.75)---- %reference comments above for sharp bench scanner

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
xh_cs = zeros(n, nlams);
for k= 1:nlams
    X = (G+ lams(k)*eye(n))\B;
    xb = X(:,1); 
    Xv = X(:, 2:end);
    Xh = xb+Xv;
    err_cs(k) = mean(sqrt(sum((Xh-x0c).^2,1)))/norm(x0c);
    blur_cs(k) = sqrt(sum((xb-x0c).^2,1));
    noise_cs(k) = mean(sqrt(sum(Xv.^2,1)));
    res_cs(k) = mean(sqrt(sum((Acs*Xh - (y0+V)).^2,1)));
    xh_cs(:,k)= Xh(:,1);
end
nv_cs = mean(sqrt(sum(V.^2,1)));
[~, kb_cs] = min(err_cs);
kr_cs = find(res_cs <= nv_cs, 1, 'last');
fprintf("(E3) Clinical Sharp: best lambda = %g (error %.3f), residual rule lambda = %g (error %.3f)\n", ...
    lams(kb_cs), err_cs(kb_cs), lams(kr_cs), err_cs(kr_cs));

% visualization
figure;
% (a) plot error against lambda
subplot(1,2,1);
semilogx(lams, err_cs, 'o-');
xticks(lams);
grid on;
xlabel('\lambda');
ylabel('relative error');
title('error vs \lambda (avg of 5 draws)');
% (b) plot blur and noise against lambda
subplot(1,2,2);
loglog(lams, blur_cs, 'o-', lams, noise_cs, 's-');
grid on;
xticks(lams);
legend('blur ||A_\lambda^\dagger y_0 - x||', 'noise ||A_\lambda^dagger v||', 'location', 'southoutside');
xlabel('\lambda');
ylabel('error size');
title('blur and noise');
sgtitle('(E3) Clinical Sharp: Error Plots');
% (c) 3 reconstructions for lambda
show = [1, kb_cs, nlams];
figure;
for d=1:3
    subplot(1,3,d);
    imagesc(reshape(xh_cs(:, show(d)),64,64));
    axis image;
    colorbar;
    title(sprintf('%s: \\lambda = %g', labl{d}, lams(show(d))));
end
colormap gray;
sgtitle("(E3) Clinical, Sharp: Reconstructions for Different Lambda");

%---clinical, blurry (w=3)--- %reference comments above for bench, sharp
Acb = make_forward(Pc, Qc, Dc, 3);
Acb(Acb < 1e-6) = 0;
Acb = sparse(Acb);
y0 = Acb * x0c;
[m,n] = size(Acb);

V = zeros(m, ndraw);
for k=1:ndraw
    [~, V(:,k)] = measure(Acb, x0c, nu);
end

G = full(Acb'*Acb);
B = Acb'*[y0,V];

err_cb = zeros(1, nlams);
blur_cb = zeros(1, nlams);
noise_cb = zeros(1, nlams);
res_cb = zeros(1, nlams);
xh_cb = zeros(n, nlams);

for k=1:nlams
    X = (G + lams(k)*eye(n))\B;
    xb = X(:,1);
    Xv = X(:, 2:end);
    Xh = xb + Xv;
    err_cb(k) = mean(sqrt(sum((Xh-x0c).^2,1)))/norm(x0c);
    blur_cb(k) = sqrt(sum((xb-x0c).^2,1));
    noise_cb(k) = mean(sqrt(sum(Xv.^2,1)));
    res_cb(k) = mean(sqrt(sum((Acb*Xh - (y0+V)).^2,1)));
    xh_cb(:,k) = Xh(:,1);
end

nv_cb = mean(sqrt(sum(V.^2,1)));
[~, kb_cb] = min(err_cb);
kr_cb = find(res_cb  <= nv_cb,1,'last');
fprintf('(E3) Clinical, Blurry: best lambda = %g (error %.3f) residual lambda = %g (error %.3f)\n', ...
    lams(kb_cb), err_cb(kb_cb), lams(kr_cb), err_cb(kr_cb));

%visualizing
figure;
% (a) plot error against lambda
subplot(1,2,1);
semilogx(lams, err_cb, 'o-');
xticks(lams);
grid on;
xlabel('\lambda');
ylabel('relative error');
title('error vs \lambda (avg of 5 draws)');
% (b) plot blur and noise
subplot(1,2,2);
loglog(lams, blur_cb, 'o-', lams, noise_cb, 's-');
xticks(lams);
grid on;
legend('blur ||A_\lambda^\dagger y_0-x||', 'noise ||A_\lambda^\dagger v||', ...
    'Location', 'southoutside');
xlabel('\lambda');
ylabel('error size');
title('blur and noise');
sgtitle('(E3) Clinical, Blurry: Error Plots');
%(c) 3 reconstructions
show=[1, kb_cb, nlams];
figure;
for d=1:3
    subplot(1,3,d);
    imagesc(reshape(xh_cb(:,show(d)),64,64));
    axis image;
    colorbar;
    title(sprintf('%s: \\lambda = %g', labl{d}, lams(show(d))));
end
colormap gray;
sgtitle('(E3) Clinical, Blurry, Reconstructions for Different Lambda');

%% E4 - point-spread function atlas (clinical) %will add comments to code later
% PSF at pixel j = reconstruction of one bright pixel: A_lam^dag (A e_j) = R e_j = column j of R.
% Report its peak R_jj (how much of the point comes back) and its RMS spread (how wide it smears)
p = 64; n = p^2; %clinical scanner dimensions
ws = 0.75; %sharp w
lamsE4 = [0.1 1 10]; %given values of lambda

%for {i,j}th pixel, index k = i + (j-1)p
jcen = 32 + (32-1)*p; %center pixel (32, 32)
jed = 1 + (32-1)*p; %edge pixel (1, 32)
jk = 1 + (1-1)*p; %corner pixel (1,1)
js = [jcen jed jk]; %vector of 3 pixels
positions = {'center', 'edge', 'corner'}; %labels for each pixel position

Gc = full(Acs'*Acs); %nxn square matrix (A'A) for clinical sharp scanner
sigmak = sum(Pc.^2, 2);

peak = zeros(3,3);
spread = zeros(3,3);

figure('Position', [100 100 900 850]);

for a=1:3
    PSF = (Gc + lamsE4(a)*eye(n))\Gc(:,js); %
    for b=1:3
        j = js(b);
        r = PSF(:,b);
        Dj = sigmak + sigmak(j) - 2*Pc*Pc(j, :)';
        peak(a,b) = r(j);
        spread(a,b) = p*sqrt(sum(Dj.* r.^2)/sum(r.^2));
        subplot(3,3, ((a-1)*3+b));
        imagesc(reshape(r,p,p)); 
        axis image; colorbar;
        title(sprintf('%s, \\lambda = %g', positions{b}, lamsE4(a)));
    end
end
sgtitle("(E4) PSF For Clinical Sharp")

%tabulate peak and spread
fprintf('\n(E4) PSF Peak R_jj / RMS Spread (px):\n');
fprintf('lambda     center           edge            corner\n');
for a=1:3
    fprintf('%-8g %.3f / %.2f       %.3f / %.2f     %.3f /  %.2f\n',  lamsE4(a), ...
        peak(a,1), spread(a,1), peak(a,2), spread(a,2), peak(a,3), spread(a,3));
end


