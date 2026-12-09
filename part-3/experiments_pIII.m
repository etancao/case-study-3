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
