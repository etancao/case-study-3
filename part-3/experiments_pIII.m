%% SETUP
%clinical scanner
p = 64; q = 32; n = p^2;

[Pc, Qc, Dc]= makegeo(p,q);
X0c = make_phantom(p, 'shepp');
x0c = X0c(:);
Acs = make_forward(Pc, Qc, Dc, 0.75);
Acs(Acs < 1e-6) = 0; Acs = sparse(Acs);
lam_best = 10;

%% (E5) Finding it (clinical)
%show x1, reconstruction xh of y1 = Ax1+v @best lambda from E3, + anomaly's
%image Rr. Tabulate CR, sigma_bg, and CNR for lambdas [0.1, 1, 10, 100,
%1000]
p = 64; nu = 0.01;
%choose center somewhere in brain region, normalize. choose (45,45)
cen = [(45-0.5)/p, 1-(45-0.5)/p]; %normalize pixel center
X1c = add_anomaly(X0c, cen, 3, 0.1);
x1c = X1c(:);
delta = x1c - x0c; %anomaly

%background region, typical noise away from anomaly, choose (48, 22)
cenbg = [(22-0.5)/p, 1-(48-0.5)/p];
bgmask = add_anomaly(zeros(p), cenbg, 5, 1) > 0;


%reconstruct @best lambda;
[y1, ~] = measure(Acs, x1c, nu);
xh1 = reg_recon(Acs, y1, lam_best);
Rdelta = reg_recon(Acs, Acs*delta, lam_best);

figure('position', [100 100 1200 400]);
subplot(1,3,1);
imagesc(X1c);
axis image; colorbar; hold on;
contour(bgmask, [0.5,0.5], 'r'); %red outline for background image
title('x_1 = x_0 + \delta');
subplot(1,3,2);
imagesc(reshape(xh1, p,p)); %reconstruction of x_hat at lambda = 10
axis image; colorbar;
title('reconstruction @best lambda=10');
subplot(1,3,3);
imagesc(reshape(Rdelta,p,p)); %reconstruction of anomaly
axis image; colorbar;
title('anomaly image R\delta');
colormap gray;
sgtitle('(E5) clinical, sharp, anomaly r = 3pixels, a = 0.1, \nu = 0.01');

%tabulate data
lamsE5 = [0.1,1,10,100,1000];
CR5 = zeros(1,5);
sig5 = zeros(1,5);
CNR5 = zeros(1,5);

for a = 1:5
    [CR5(a), sig5(a), CNR5(a)]=detectability(Acs, lamsE5(a), delta, nu, bgmask);
end
fprintf('\n(E5) lambda      CR      sigma_bg        CNR\n');
for a=1:5
    fprintf('       %-8g    %.3f    %.4f        %.2f\n', lamsE5(a), CR5(a), sig5(a), CNR5(a));
end

%% (E6) How Small, How Subtle; @lambda = 10
rs = [1,2,3,5];
as = [0.05,0.1,0.2];

% ---sharp w = 0.75--- 
CR6s = zeros(4,3);
sig6s = zeros(4,3);
CNR6s = zeros(4,3);
for a = 1:4
    for b=1:3
        X1 = add_anomaly(X0c, cen, rs(a), as(b));
        [CR6s(a,b), sig6s(a,b), CNR6s(a,b)] = detectability(Acs, lam_best, X1(:)-x0c, nu, bgmask);
    end
end

%---blurry w=3---
Acb= make_forward(Pc, Qc, Dc, 3);
Acb(Acb < 1e-6)=0; Acb = sparse(Acb);
CR6b = zeros(4,3);
sig6b = zeros(4,3);
CNR6b = zeros(4,3);
for a = 1:4
    for b = 1:3
        X1 = add_anomaly(X0c, cen, rs(a), as(b));
        [CR6b(a,b), sig6b(a,b), CNR6b(a,b)] = detectability(Acb, lam_best, X1(:)-x0c, nu, bgmask);
    end 
end

%smallest anomaly w CNR >=4 for each w
fprintf('\n(E6) smallest r with CNR >= 4:\n')
for a =1:3
    sh = find(CNR6s(:,a) >=4, 1);
    bl = find(CNR6b(:,a) >=4, 1);
    if isempty(sh)
        s1 = 'none';
    else
        s1 = sprintf('r = %d', rs(sh));
    end
    if isempty(bl)
        s2 = 'none';
    else
        s2 = sprintf('r = %d', rs(bl));
    end
    fprintf('a = %.2f: sharp %s, blurry %s\n', as(a), s1, s2);
end
%CNR values for every r and a
fprintf('\n(E6) lambda = 10       Cr    sigma_bg  CNR(a=0.05)  CNR(a=0.1)   CNR(a=0.2)\n')
for a=1:4
    fprintf('  sharp,  r = %d     %.3f    %.4f     %6.2f       %6.2f      %6.2f\n', ...
        rs(a), CR6s(a), sig6s(a), CNR6s(a,1), CNR6s(a,2), CNR6s(a,3));
end
for a = 1:4
    fprintf('  blurry, r = %d     %.3f    %.4f     %6.2f       %6.2f      %6.2f\n', ...
        rs(a), CR6b(a), sig6b(a), CNR6b(a,1), CNR6b(a,2), CNR6b(a,3));
end

%% (M1 - M3) setups
[~, ~, ~, side, pairs] = makegeo(64, 32);
ia = pairs(:,1); ib = pairs(:,2); %detector # of each measurements
m = size(Acs, 1); n = size(Acs,2);
lamD = 1; %let lambda = 1

%build M2, M3 for E7;
%M2 = blocked side, so drop every measurement for a single side (top)
K2 = find(side(ia) ~= 1 & side(ib) ~= 1);

%M3 = one sided access, keep only measurements with both detectors on both
%left or bottom
lb = (side == 3) | (side == 4);
K3 = find(lb(ia) & lb(ib));

%% (E7) what is lost? M2, M3, w/ clinical sharp
Ks = {(1:m)', K2, K3};
namesK = {'full scan', 'M2 no top side', 'M3 only bottom and left'};

%choose pixels for PSFs, near top and bottom (for M2)
jt = 9 + (32-1)*p; %(9,32)
jb = 57 + (32-1)*p; %(57,32);

nK = zeros(1,3); 
relerr = zeros(1,3);
rec = zeros(n,3);
psf_t = zeros(n,3); %psf for top pixel
psf_b = zeros(n,3);  %psf for bottom pixel
%iterating over 3 draws
for a = 1:3
    AK = Acs(Ks{a}, :); %remaining entries in A
    nK(a) = numel(Ks{a}); %|K|
    [yK, ~] = measure(AK, x0c, nu);
    xhK = reg_recon(AK, yK, lamD); %x hat reconstruction
    relerr(a) = sqrt(sum((xhK - x0c).^2,1))/sqrt(sum((x0c).^2));
    %recoverability
    G = full(AK'*AK);
    Z = (G + lamD*(eye(n)))\G;
    rec(:,a) =  diag(Z);
    psf_t(:,a) = Z(:,jt);
    psf_b(:,a) = Z(:,jb);
end

fprintf('\n(E7) lambda = %g, nu = %g\n', lamD, nu);
for a = 1:3
    fprintf('  %-24s |K| = %4d   relative error = %.3f\n', namesK{a}, nK(a), relerr(a));
end

%recoverability map
figure('position', [100 100 1200 400]);
cmax = max(rec(:));
for a = 1:3
    subplot(1,3,a);
    imagesc(reshape(rec(:,a), p, p));
    axis image; colorbar; 
    clim([0 cmax]);
    title(sprintf('%s (|K| =%d',namesK{a}, nK(a)));
end
sgtitle('(E7) Revcoverabiliity maps (diag(R_K)), \lambda - 1');

%PSFs near missing top side and on bottom;
figure('position', [100 100 1200 750]);
cmax = max([psf_t(:); psf_b(:)]);
for a = 1:3
    subplot(2,3,a);
    imagesc(reshape(psf_t(:,a),p,p));
    axis image; colorbar;
    clim([0 cmax]);
    title(sprintf('%s: top pixel (9,32)', namesK{a}));
    subplot(2,3,a+3);
    imagesc(reshape(psf_b(:,a),p,p));
    axis image;
    colorbar;
    clim([0 cmax]);
    title(sprintf('%s: bottom pixel (57, 32)', namesK{a}));
end
sgtitle('(E7) PSFs near the missing side and opposite side');

%anomaly in M2 @lambda = 10 for blocked side, middle, opposite side
lam7 = 10;
AK2 = Acs(K2, :);
locs = [9 32; 32 49; 57 32];
nameslocs = {'blocked side', 'middle', 'opposite side'};
CR7 = zeros(1,3);
sig7 = zeros(1,3);
CNR7 = zeros(1,3);
RKd = zeros(n,3);
for t = 1:3
    i = locs(t,1);
    j = locs(t,2);
    cen7 = [(j-0.5)/p, 1-(i-0.5)/p];
    X1 = add_anomaly(X0c, cen7, 3, 0.1);
    d7 = X1(:) - x0c;
    bg7 = add_anomaly(zeros(p), cen7, 9, 1)- add_anomaly(zeros(p), cen7, 5, 1) > 0; %background
    [CR7(t), sig7(t), CNR7(t)] = detectability(AK2, lam7, d7, nu, bg7);
    RKd(:,t) = reg_recon(AK2, AK2*d7, lam7);
end

fprintf('\n(E7) M2 anomaly detectability, lambda = %g\n', lam7);
for t = 1:3
    fprintf(' %-18s (%2d,%2d):  CR = %.3f   sigma_bg = %.4f   CNR = %.2f\n', ...
        nameslocs{t}, locs(t,1), locs(t,2), CR7(t), sig7(t), CNR7(t));
end
%visualize it
figure('Position', [100 100 1200 400]);
cmax = max(RKd(:));
for t = 1:3
    subplot(1,3,t)
    imagesc(reshape(RKd(:,t), p, p)); 
    axis image; colorbar; 
    clim([0 cmax])
    title(sprintf('%s: CR = %.2f, CNR = %.1f', nameslocs{t}, CR7(t), CNR7(t)))
end
colormap gray
sgtitle('(E7) M2 (no top side): anomaly image R_K\delta, \lambda = 10');

%% E8 + M1
%m1 setup
rng(8); %repeatable
fs = [0 0.25 0.5 0.75 0.9]; %fraction lost
ndraws = 3;
nK1 = round((1 - fs)*m);
err8 = zeros(ndraws, 5);

for f = 1:5
    for draw = 1:ndraws
        K1 = sort(randperm(m, nK1(f)));
        AK = Acs(K1, :);
        [yK, ~] = measure(AK, x0c, nu);
        xh = reg_recon(AK, yK, lamD);
        err8(draw, f) = sqrt(sum((xh - x0c).^2)) / sqrt(sum(x0c.^2));  
    end
end

fprintf('\n (E8) M1 random dropouts, lambda = %g, nu = %g, n = %g pixels\n', lamD,nu, n);
for f = 1:5
    fprintf('  f = %.2f  |K| = %4d  errors = %.3f %.3f %.3f  mean = %.3f\n', ...
        fs(f), nK1(f), err8(:,f), mean(err8(:,f)));
end
fprintf('  M2 blocked side  |K| = %4d  error = %.3f   (from E7)\n', numel(K2), relerr(2));

%error against |K|, 
figure;
plot(nK1, err8, 'o', 'Color', [0.6 0.6 0.6]); hold on       % each draw
plot(nK1, mean(err8, 1), 'b-', 'LineWidth', 1.5);           % mean of the 3 draws
plot(numel(K2), relerr(2), 'rs', 'MarkerSize', 10, 'MarkerFaceColor', 'r');  
xline(n, 'k--', '|K| = n');
grid on;
xlabel('|K|'); %# of measurements kept
ylabel('relative error');
title('(E8) error vs # of measurements');
legend('draws (M1)', '','', 'mean(M1)', 'M2 blocked side', 'location', 'northeast');

%M1 vs M2 for same |K|
K1h = sort(randperm(m, numel(K2)));
AK1 = Acs(K1h, :);
G = full(AK1'*AK1);
rec_M1 = diag((G+lamD*eye(n))\G);

figure('position', [100 100 900 400]);
cmax = max([rec_M1; rec(:,2)]);
subplot(1,2,1);
imagesc(reshape(rec_M1, p,p));
axis image; colorbar;
clim([0 cmax]);
title(sprintf('M1 (random dropout) |K| = %d', numel(K1h)));
subplot(1,2,2);
imagesc(reshape(rec(:,2),p,p));
axis image; colorbar;
clim([0 cmax]);
title(sprintf('M2 (blocked top) |K| = %d', numel(K2)));
sgtitle('(E8) recoverability at same |K|, M1 vs M2, \lambda = 1');
%overlaps AkAk'
AK2 = Acs(K2, :);
An1 = AK1 ./ sqrt(sum(AK1.^2, 2));
An2 = AK2 ./ sqrt(sum(AK2.^2, 2));
G1 = full(AK1 * AK1');
G2 = full(AK2 * AK2');
nk = numel(K2);
mc1 = (sum(C1(:)) - nk) / (nk*(nk-1));  
mc2 = (sum(C2(:)) - nk) / (nk*(nk-1));

fprintf('\n (E8) same |K| = %d, M1 error = %.3f, M2 error = %.3f\n', nk, mean(err8(:,3)),relerr(2));
fprintf('mean cos(theta) bt kept rows:  M1 = %.4f,  M2 = %.4f\n', mc1, mc2);
fprintf('mean recoverability:  M1 = %.3f,  M2 = %.3f\n', mean(rec_M1), mean(rec(:,2)));